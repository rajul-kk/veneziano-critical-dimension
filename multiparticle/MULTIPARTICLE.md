# Multi-particle consistency of the (m², r) family

Conventions: mostly-plus metric, α' = 1, planar variables X_ij = (p_i+...+p_{j-1})², external scalar φ of mass² m², levels
X = −(m²+n). c = 1+m², e = 1+c = 2+m². The four-point function is A(s,t) of the parent folder, residues
R_n(t) = (1+t+r−m²)_n/(1+r)_n, R_0 = 1.

## Results in one table

| | Statement | Status |
|---|---|---|
| Theorem 1 | For m² > −1, every member of the family that passes the four-point test has n-point amplitudes for all n with exact factorisation on all poles, dihedral symmetry and a positive state space. So target (A), a no-go for r ≠ 0 from those hypotheses alone, is **false** | PROVED; which (m², r, D) pass at four points is COMPUTER-ASSISTED (parent folder) |
| Theorem 2 | The Koba-Nielsen (r = 0) amplitudes with m² > −1 violate unitarity in every D ≥ 3. One six-point residue, at level 2 in the middle channel, is enough | PROVED by hand; checked by exact algebra (`sixpoint.py`); from the residue vectors on, checked in Lean (`../lean/`) |
| Corollary 3 | For r ≠ 0, an extension whose three six-point residues are close enough to the Koba-Nielsen ones is excluded | PROVED, no explicit radius |
| Proposition 4 | Six legs is the minimum: Koba-Nielsen four- and five-point functions alone can always be completed, for −1 < m² ≤ 1/3 and D < D_c(m²) | PROVED given the parent Theorem 1 (COMPUTER-ASSISTED) |
| Remark 5 | The "twisted half-ladder" exclusion of m² = 0 in arXiv:2609.28617 Sec. 4.4 uses an inequality that unitarity does not imply. Its conclusion still holds, by Theorem 2 | PROVED |
| Theorem 6 | Every member with m² > −1 below its critical dimension, r ≠ 0 included, has an explicit five-point amplitude: one integral with all five channels, exact factorisation, bounded at high energy. So no no-go for r ≠ 0 can come from five points, even with duality and boundedness | PROVED by hand given the four-point input; symbolic and numerical checks in `fivepoint.py` |
| Theorem 7 | m² = −1, 0 ≤ r ≤ 1, D ≤ D_c: an extension to all n exists with a massless gauge vector, gauge invariance, exact factorisation and positive norms (no high-energy control) | ARGUED by hand, using the standard massive spin-j Lagrangians; one estimate is only sketched, no computer check |
| Theorem 8 | The same members (r ≥ 0) have a six-point amplitude with exact factorisation at **all** levels, one positive state per level and spin, that decays when any one channel variable goes to infinity | PROVED by hand; the key matching identity checked exactly at levels 1 and 2 (`sixbound.py`) |
| Theorem 9 | That six-point amplitude can be chosen bounded in all nine variables jointly, on Re(X+m²) ≥ δ. The growth at level 1 is no obstruction | PROVED by hand; degree count and the level-1 building block checked in `jointbound.py` |
| Theorem 10 | Strict Regge behaviour, A ~ s^α(t) for all t, already forces r = 0 at four points: for r > 0 there is a fixed term r/((Y_t−1)Y_s) | PROVED by hand, its sum rule checked in Lean (`../lean/`); the conclusion is KNOWN (arXiv:2406.02665) |
| Theorem 11 | The five-point amplitude of Theorem 6 has Regge behaviour on the leading trajectory wherever α(t) > −1 | PROVED by hand, checked numerically (`regge.py`) |
| Theorem 12 | For m² > −1, r ≥ 0, a unitary bounded four-point amplitude always extends to **all n** with exact factorisation, positive norms and a joint bound on Re(X+m²) ≥ δ. No no-go exists under these conditions | PROVED by hand; its algebra checked exactly in `allpoint.py` |
| Theorem 13 | The six-point amplitude can be chosen with Regge behaviour, for α(t) > −1, in each of the nine channels, r ≠ 0 included | PROVED by hand; the inequality, the degrees and the starting term checked (`regge6.py`) |
| Theorem 14 | For m² > −1, r ≥ 0, A_4 extends to **all n** with exact factorisation, positive norms, the joint bound **and** Regge behaviour for α(t) > −1 in every channel. It rests on a four-point formula without a w-average | PROVED by hand; the graph rules checked exactly for n = 4 to 7 (`dressed.py`), the estimates by hand only |
| Theorem 24 | Residue pairing (arXiv:2610.01101) holds at four points for every r, but at five points, levels ≤ 2, it forces r = 0. Theorem 14's amplitudes violate it at levels (1,1) | PROVED by hand; (b) also by an exact linear solve at five values of r (`pairing.py`) |
| Theorem 25 | Pairing follows from the disc monodromy phases plus no crossed-channel state of mass² 2m² − K, K ≥ 0; its failures are residues of such states. The same assumptions force r = 0 already at four points | PROVED by hand; contour identity checked exactly (`pairing.py`) |
| Theorem 26 | No family assumed. Integer-spaced levels, positive norms, tensor rank ≤ level and residue pairing at six points (levels ≤ 2) leave two cases: a tower of scalars with equal couplings, or m² = −1, D ≤ 26 and the residues of the bosonic string | PROVED given Theorem 2: by hand, except the classification of paired residues at these levels, which is an exact linear solve (`uniqueness.py`). For all n and all levels it is Eq. S34 of arXiv:2610.01101, cited |
| Theorem 28 | Five-point pairing with unknown masses forces the Coon spectrum (index rule). With the rule c ≤ 0 and no gap larger than the first it forces evenly spaced levels. With Theorem 26: spacing, m² = −1 and D ≤ 26 all come out (Corollary 29) | PROVED; two pairing relations by hand, the rest in Lean (`../lean/Spectrum.lean`); full equations solved in `spectrum.py` |
| Theorem 30 | Superstring-type (Neveu-Schwarz) amplitudes with a free mass: a state of negative norm at six points for every m² > −½ and every D, so m² = −½ and D ≤ 10. Their residues pair too, but pairing does not single them out at the levels tested | Norm PROVED by exact computation plus a hand degree count (`superstring.py`); (a) checked at exact points |
| Theorem 31 | Closed-string type (permutation symmetric) amplitudes with −1 ≤ m² < 0: five-point pairing forces evenly spaced levels under either rule. No Coon spectrum | PROVED: key identities symbolic (`closed.py`), induction by hand; author only |
| Theorem 32 | The integral over R^N has positive norms only for N = 1 (open string summed over orderings) and N = 2 (closed string) | PROVED; known in substance (Green and Thorn 1991) |
| Theorem 33 | Five gluons with maximal supersymmetry: monodromy, massive poles only at the integers, no tachyon and a bound on the degree of the residues fix every maximal residue to be the open superstring's | PROVED by hand using the classification of arXiv:2610.01101; refereed (`../independent/review33/`): correct with repairs, the repairs checked by the author only |
| Theorem 34 | Any number of gluons with 16 supercharges: disk monodromy, no tachyon, massless poles from the vector multiplet with the SYM vertex, and the growth bound M4 (string slope, intercept below 2, control at complex boosts) force the open superstring amplitudes for all n; the evenly spaced spectrum comes out | PROVED by hand from facts quoted from the literature (`allgluon.py`, `attack34/`); refereed twice: correct with repairs (`independent/review34/`, `independent/review34b/`); the last repairs are to the wording of M4 and the proof, checked by the author only |
| Theorem 35 | The same for gluons alone, 4 ≤ D ≤ 10, without supersymmetry: monodromy, no tachyon, massless poles from gluon exchange with the Yang-Mills vertex, and the same growth bound give the superstring's gluon amplitudes for all n | PROVED by hand from the steps of Theorem 34; two ingredients checked numerically (`allgluon.py`); the case n = 4 repaired after `../independent/attack58/`; not refereed |
| Theorem 39 | If the n − 1 insertions of one leg obey two linear relations with unknown coefficients in the s_ij, for every n, the relations are the string monodromy relations with one α', or the field-theory ones, or their continuation to complex α' | PROVED by hand (`monodromy.py` checks the functional equation); refereed (`../independent/review39/`): correct with repairs, the repairs checked by the author only |
| Theorem 40 | In 10D with 16 supercharges, those two relations, no tachyon, SYM massless factorisation with real poles and the growth bound leave only super-Yang-Mills and the open superstring | PROVED by hand from Theorems 34 and 39; refereed (`../independent/review39/`): correct with repairs, the repairs checked by the author only |
| Proposition 41 | The two-relation hypothesis of Theorem 39 is minimal rank for one leg; it implies minimal rank (n−3)! and follows from it at n = 4, 5, but not at n = 6 (explicit counterexample) | PROVED by hand with the rank count in (d) exact modulo a prime; refereed (`../independent/review39/`): correct with repairs, the repairs checked by the author only |
| Proposition 42 | The counterexample extends to seven points (existence, not explicit). Open for all n together | PROVED by hand with a computer enumeration of 18922 strata (`extend7.py`, `star7.py`), both redone by the referee; refereed (`../independent/review39/`): correct with repairs, the repairs checked by the author only |
| Proposition 44 | Minimal rank up to n legs never gives (R) at n (n = 6, 7, 8). With 16 supercharges, no massive poles, rational amplitudes and the growth bound give super-Yang-Mills with no relation between orderings assumed | PROVED by hand, ranks in (a) exact mod p (`contact.py`); (b) rests on step 5 of Theorem 34 and is implied by known BCFW results; refereed (`../independent/review39/`): correct with repairs, the repairs checked by the author only |
| Proposition 45 | Minimal rank with soft growth, imposed up to any finite n, does not give strings: satellite terms survive | PROVED by hand; the fall-off of the dressing checked at four and five points (`satellite.py`); refereed (`../independent/review39/`): correct with repairs, the repairs checked by the author only |
| Theorem 48 | Gravity forced by gluons: four gluons with 16 supercharges, SU(N ≥ 4), whose orderings obey field-theory relations and whose single traces have a massive pole, must exchange a colour-singlet spin-2 state below the first massive level, i.e. a graviton if there is a mass gap | PROVED by hand, statement repaired after a partial referee report (finite spin at each mass, complex softness, massless singlets of spin ≤ 2); steps 4 and 5 now rest on the Lemma before Theorem 55, which the referee accepted; checked on the heterotic string, levels 1 to 6 (`forced.py`) |
| Proposition 47 | Four gravitons, no halves: if the amplitude is built from finitely many Gamma functions, the levels are evenly spaced up to finitely many, and it is Virasoro-Shapiro times a rational function | PROVED by hand; the rational factor is not excluded; author only |
| Proposition 49 | Positivity excludes the six-point satellites of Proposition 45 for either sign | PROVED by hand; the kernel checked numerically (`satpos.py`); other satellites not covered; author only |
| Proposition 50 | The gravity of Theorem 48 has no lower bound in terms of the gluon coupling and the lightest massive level, from four gluons | PROVED by hand (mixtures of heterotic amplitudes); arithmetic in Lean; author only |
| Proposition 51 | Five gluons give no bound either; the mixtures fail at six gluons; whether external gravitons exclude them is open | PROVED by hand; variance step in Lean; (c) corrected after `../independent/attack58/` |
| Proposition 52 | Gluon-graviton scattering still gives no bound; adding graviton-graviton scattering leaves only one string scale in any mixture, so K = g²/m_1 there | PROVED by hand; algebra of (b) in Lean, inputs checked by `ghscat.py`; not a bound for general amplitudes; author only |
| Proposition 53 | The full system gggg, gggh, gghh, hhhh does not give K ≥ g²/m_1 either: explicit amplitudes with K = 5/6, and K → 0 by mixing if one explicit set is positive at every level | NUMERICAL: certificates in 4D, SU(4), levels 1 to 25, 30, 40, 60, 80 (`gravsdp.py`), recomputed after three errors were found; the mixing step is proved by hand; author only |
| Proposition 54 | Gravity against the gluon coupling to the first massive level: K ≥ σ_1 is false, and no bound K ≥ cσ_1 can follow from positive sum rules, because an infinite spin tower at one mass has no gravity at all | (a), (b) PROVED by hand, (a) checked by `tower.py`; (c) NUMERICAL (`gravmin.py`, `gravsdp_D.json`); whether some c > 0 holds with finite spins is OPEN; author only |
| Theorem 55 | A single-trace gluon resonance of spin up to J + 3 needs a colour singlet of spin ≥ J + 2 at strictly smaller mass; with a mass gap the first massive level is fixed up to one number (J = 0). The heterotic string saturates this at every level | PROVED by hand under the assumptions of Theorem 48 plus softness at t = 0 after removing the graviton pole; sums checked by `ladder.py`, tested by `gravmin.py spin4`; refereed: correct with repairs, made since |
| Theorem 56 | Theorems 48 and 55 hold for every simple gauge group except SU(2), including SO(32) and E8; for the exceptional groups the KK relations need not be assumed | PROVED by hand; colour step checked by `groups.py`; refereed: correct with a sign repaired; the SU(2) exception is real |
| Theorem 57 | One massive pole in the single traces (lowest mass M_1) with field-theory relations forces gluon resonances of unbounded spin and, for every even n ≥ 2, a colour singlet of spin ≥ n + 2 with mass ≤ n·M_1 | PROVED by hand under the assumptions of Theorem 55 with Regge intercept 2 at t = 0; the interpolation inequality checked by `tower57.py`; attacked without finding an error (`../independent/attack58/`), not refereed |
| Six gluons, Proposition 61 | Six gluons fix the four-gluon amplitude of case 3 up to two solutions (PUBLISHED by others, arXiv:2612.39162). Ours: finite spin alone gives even spacing up to finitely many missing levels; in D = 10 the second solution is excluded for every simple group of rank ≥ 3 (with the published graviton bound this is one line) | 61 PROVED by hand, with exact arithmetic for levels 1 to 3 (`sixgluon.py`); author only |
| Theorem 46 | Gravity directly: graviton trees with 32 supercharges, no massive poles and growth softer than spin 4 are those of supergravity for all n, with no assumption on halves | PROVED by hand; growth of supergravity checked for MHV, n = 4 to 7 (`gravgrowth.py`); in substance known (arXiv:0808.1446); author only |
| Theorem 43 | Combined statement: two relations per inserted gluon, no tachyon, Yang-Mills at low energy and soft growth leave only Yang-Mills or the open superstring for all n in 10D, without supersymmetry; by the standard KLT kernels, N = 0 supergravity or type II | PROVED by hand from Theorems 35, 39 and 40; refereed (`../independent/review39/`): correct with repairs, the repairs checked by the author only; Theorem 35 itself is not yet reviewed |
| Corollary 36, Proposition 37 | Gravity: if both chiral halves of the KLT formula obey the rules of Theorem 35, the graviton amplitudes are type II for all n. At four points with 32 supercharges a growth bound on the graviton amplitude alone replaces the one on the halves | PROVED by hand, 36 given Theorem 35; short; author only |
| Remark 38 | The known one-parameter deformation of the four-graviton amplitude passes the published six-point condition only at ε = 0 and at ε = 2, where it has a ghost | Exact identity (`gravity.py`); the condition is quoted and assumes peculiar parity |
| Theorem 15 | m² = −1, r > 0, D < D_c: a **five-point** amplitude with a massless gauge vector, gauge invariance, exact positive factorisation, boundedness and Regge behaviour for α(t) > −1 | PROVED by hand given Theorem 14's estimates; algebra checked exactly (`gauge5.py`) |
| Theorem 16 | m² = −1, r > 0: the two-vector two-scalar amplitudes required by Theorem 15 exist, gauge invariant, positive in the Aφ channels, bounded, with weak Regge behaviour | PROVED by hand for A(AAφφ), its residues checked exactly to level 5 (`vector2.py`); A(AφAφ) by the same argument, not computed |
| Theorem 17 | m² = −1, D ≥ 4: the fixed-s sum rules of A(AAφφ) with positivity exclude no r | PROVED by hand; limit and test functions checked numerically |
| Theorem 18 | m² = −1, D = 4 kinematics: four-vector scattering, alone or coupled to AAφφ and φφφφ, gives no bound on r from sum rules, crossing and positivity | By hand, with one input checked numerically (levels 1–40, 60, 80, 120) |
| Lemma 19 | m² = −1: a vector emitted from the external φ lines at five and six points is gauge invariant with Regge behaviour in every channel; the Low completion is not | Algebra exact; Regge exponents numerical (5 and 9 channels) |
| Theorem 20 | m² = −1: the full five-point amplitude A(Aφφφφ), all poles in all five channels, gauge invariant, bounded, Regge-behaved | Proof by hand; built and checked numerically with levels 0 to 2 |
| Theorem 21 | m² = −1, r > 0: a **six-scalar** amplitude with a massless gauge vector, exact factorisation, positive norms, joint bound and Regge behaviour | Proof by hand; built and checked numerically with levels 0 and 1 |
| | r ≠ 0, m² = −1 with a high-energy condition at seven or more points; Regge behaviour averaged along the poles (forward limit 8/log m gives no contradiction; no example found, `strict.py`) | OPEN |

## 1. No no-go without a high-energy hypothesis

**Hypotheses on a system of amplitudes (H).**
- H1. States: φ, and at each level n ≥ 1 finitely many massive symmetric traceless tensors, all with positive norm.
- H2. For every cyclic word of external states the colour-ordered amplitude is meromorphic in the independent X_ij, polynomial in
  polarisations, real, with only simple poles, on X_ij = −(m²+n), n ≥ 0.
- H3. On every such pole the residue is exactly the sum over the states of that level of A_left A_right.
- H4. Cyclic invariance and reflection, A(1..n) = ∏η_i A(n..1) with η = (−1)^spin. For real amplitudes this is hermiticity,
  A(n..1; −p) = A(1..n; p)*, because reversing all momenta gives (−1)^(sum of spins).

H3 makes maximal residues polynomial, and makes every Gram, Hankel or Cauchy-Schwarz condition on residues hold automatically.

**Theorem 1.** Let D ≥ 3 be an integer, m² > −1, and let A(s,t) = A(t,s) be any real meromorphic function with only simple poles at
s, t = m²+n, whose residues are polynomials of finite degree with non-negative partial-wave coefficients in D (coefficients of the traceless parts of
(k·k')^j, k = (p_1−p_2)/2, k' the mirror image), and R_0 = 1. Then a
system satisfying H1-H4 exists whose φφφφ amplitude is exactly A. One state per (level, spin) suffices.

This applies to every (m², r) with −1 < m² ≤ 1/3, 0 ≤ g ≤ 2 and 3 ≤ D ≤ D_c(m², r).

*Proof.*
1. *Three points.* For each non-zero coefficient take one state Φ_{n,j}, with A(φ,φ,Φ_{n,j}) = g_{n,j} (z·k)^j, k = (p_1−p_2)/2,
   g² > 0 fixed by the four-point coefficient. A(φφφ) = 1. All other three-point couplings may be any real
   constants compatible with H4, for example 0.
2. *Function space.* For a word W of n ≥ 4 states let T_W be the finite-dimensional space of polynomials in z_i·z_l and z_i·p_l of
   degree j_i in z_i (modulo z_i² = 0, z_i·p_i = 0, momentum conservation). Amplitudes are T_W-valued meromorphic functions on C^N,
   N = n(n−3)/2, the X_ij being coordinates. Possible poles are coordinate hyperplanes, locally finite in number. Sewing two
   amplitudes with a spin-j projector is polynomial in all remaining X, because M² = m²+n > 0 for n ≥ 1.
3. *Prescribed residues.* Induct on n. On the hyperplane H_a of a chord a at some level put F_a = Σ_states A_left A_right, known from
   fewer legs. F_a has simple poles only on chords compatible with a, and is polynomial in the chords crossing a. For compatible a, b
   both Res_b F_a and Res_a F_b equal the same triple product summed over both sets of states; for crossing chords both vanish.
4. *Local solution.* Near any point let S be the finite set of hyperplanes through it, x_a their coordinates. If S is not empty pick
   a, extend F_a constantly in x_a, and set f_1 = F_a/x_a. The remaining data F'_b = F_b − (Res_b F_a)/x_a have no pole on x_a = 0
   and still satisfy the symmetry of step 3, since residues along coordinate hyperplanes commute. Repeat with S∖{a}. The sum has all
   the required residues.
5. *Global solution.* Two local solutions differ by a function with simple poles and zero residues, which is holomorphic. The additive
   Cousin problem on C^N is solvable (H¹(C^N, O) = 0), so a global solution exists. For φφφφ take the given A, which qualifies.
6. *Symmetry.* The residue conditions are affine and invariant under the dihedral stabiliser of W and under
   f(X) → conj f(conj X). Averaging a solution over these gives H4 and reality. ∎

For integer D and many legs the X_ij obey Gram constraints; the amplitudes are then the restrictions of the functions above.

**The ambiguity, concretely.** Four-point data fix only g_{n,j}. At levels ≤ 1 (scalar S, vector V) the couplings SφS, SφV and the two
VφV structures are four free real numbers, so the level (1,1) five-point residue and the level (1,1,1) six-point residues are not
determined. On top of that every A_n, n ≥ 5, may be shifted by any entire dihedral-invariant function.

**What this means.** The bosonic string, r ≠ 0 and even the Veneziano amplitude at m² = 0 are on the same footing here. Any theorem that
excludes r ≠ 0 must use something not in H: a dispersion relation or Regge bound for n ≥ 5, a worldsheet-type integrand, or another
rule that ties higher-point residues to the four-point function. The constructed amplitudes have no claimed high-energy behaviour, so
they are counterexamples to a no-go theorem, not candidate theories.

**m² = −1 is not covered.** There level 1 is massless, the projector in step 2 does not exist, and gauge invariance must be imposed.
At r = 0 the string itself is a solution. Theorem 7 (section 4) covers r ≠ 0.

## 2. The Koba-Nielsen family fails at six points

**Hypotheses (K).** φ is a single self-conjugate scalar. A_6 has the Koba-Nielsen residues (r = 0) at X_14 = level 2 and X_13, X_15 each at
level 0 or 1. These residues factor through a finite-dimensional positive space of level-2 states Φ_i; mirrored colour orderings have
complex-conjugate couplings. *Nothing* is assumed on degeneracy, on other residues, on Regge behaviour, or on four-point positivity.

**Theorem 2.** For every m² > −1 and every integer D ≥ 3, (K) is contradictory. For the three states |φφ⟩, |(1,0)φ⟩, |(1,1)φ⟩, projected on
level-2 scalars, the Gram matrix has

    det G = − (1+m²)⁴ / [4 (D−1) (2+m²)] < 0,

and a combination of the three, given below, has the D-independent norm −(3+2m²) / [2 (2+m²)²] < 0.

*Proof.*
1. *Residue.* With z_2, z_3, z_4 for X_13, X_14, X_15, the integrand is ∏ z^{X+m²−1} times (1−z_2)^{2p_2·p_3−c} (1−z_3)^{2p_3·p_4−c}
   (1−z_4)^{2p_4·p_5−c} (1−z_2z_3)^{2p_2·p_4} (1−z_3z_4)^{2p_3·p_5} (1−z_2z_3z_4)^{2p_2·p_5}. Put P_m = p_3+z_2^m p_2,
   Q_m = p_4+z_4^m p_5, S_m = c−2P_m·Q_m. The coefficient of z_3² is (S_1²+S_2)/2, times (1−z_2)^{2p_2·p_3−c} and its mirror image.
2. *Scalars.* Work in the rest frame of p = p_1+p_2+p_3, p² = −e. The mirror image of Q is −P', so S_m = c − 2E_mE'_m + 2 P⃗_m·P⃗'_m.
   Average over O(D−1). The residue contains only dot products, so averaging one side equals averaging both sides separately. On the side of the states this keeps the parity-even part of each scalar coupling, removes every other representation, and leaves the Gram matrix positive; parity is not assumed. The form is then diagonal in the features (1, E_1, E_1², |P⃗_1|², E_2), with weights
   (ce/2, −2c, 2, 2/(D−1), −1). Below energies are multiplied by √e, so the weights become (ce/2, −2c/e, 2/e², 2/(D−1), −1/e).
3. *States.* For X_13 at level 1 write p_2 = q/2+k, q = p_1+p_2, κ = k·p. On shell 2p_2·p_3 = (c−2)/2+2κ, √e E(p_3) = c/2,
   √e E(p_2) = (c+2)/4−κ. The coefficient of z_2 is linear in κ: the κ⁰ part defines u, the κ¹ part defines w. They are named after the level-1 spins (1,0) and (1,1), but no property of level 1 is used. It is enough that the three-point couplings are regular in κ (no simultaneous pole in the crossing channel): then positivity forces them to be linear in κ.
   Squares of spatial momenta are bilinear, not hermitian, and may be negative for larger m². The average is a polynomial identity, so it still removes all spins ≥ 1, and u, w are constant couplings, so their Gram matrix must be positive for every m².
   With s = |p⃗_3|²:

       v = |φφ⟩     = (1, e/2, e²/4, *, e/2)
       u = |(1,0)φ⟩ = ((c+2)/2, e(c+2)/4, c(c+2)²/8, s(c+2)/2 + (c−2)/2 + c(c+2)/(4e), c(c+2)/4)
       w = |(1,1)φ⟩ = (−2, −e, −c(c+2)/2, −2s + 2 − c/e, −c)

   (v is the same whether read from the six-point residue at X_13 level 0 or from the four-point function.)
4. *Two combinations.* x = u + (c+2)w/4 = (0, 0, 0, c, 0) and y = w+2v = (0, 0, 1/2, h, 1), for some h that is not needed.
   For c > 0, y_0 = y − (h/c)x = (0, 0, 1/2, 0, 1) is a combination of the three states, and

       ⟨y_0, y_0⟩ = (2/e²)(1/4) − 1/e = (1−2e)/(2e²) < 0.

   This contradicts positivity.
5. *Determinant.* The change of basis (v,u,w) → (v_0,x,y_0), v_0 = (1, e/2, e²/4, 0, e/2), is unimodular; ⟨x,x⟩ = 2c²/(D−1), x is
   orthogonal to the others, ⟨v_0,v_0⟩ = e(e−2)/8, ⟨v_0,y_0⟩ = −1/4. So
   det G = [2c²/(D−1)] · [e(e−2)(1−2e)/(16e²) − 1/16] = [2c²/(D−1)] · [−c²/(8e)]. ∎

**String test.** At c = 0, x vanishes and y_0 is no longer in the span, so the argument stops, as it must. There
⟨φφ|φφ⟩ = (26−D)/[8(D−1)], and the Gram matrix of |φφ⟩, |(2,0)φ⟩, |(2,2)φ⟩ has rank 1 and is non-negative exactly for D ≤ 26
(`moments`). The string survives.

**Checks (`sixpoint.py`).**

| Command | What it shows |
|---|---|
| `gram` | the vectors, the Gram matrix, both closed formulas, symbolically |
| `direct` | the same matrix from a separate route, the F-polynomial integrand of 2609.28617 eq. 132 with explicit rotation averages: equal at 6 exact points (c from 1/7 to 5/2, D from 3 to 26) |
| `moments` | reproduces det H_0 and the form of det H_1 in 2609.28617 eq. 142, the string values in eqs. 162-163, and the polynomial C that paper omits |
| `twist` | the numbers in Remark 5 |

The omitted polynomial, with a = m²:

    C = D³(a⁵+14a⁴+76a³+200a²+256a+128) − 8D²(a⁶+2a⁵−27a⁴−114a³−92a²+168a+224)
        + 16D(10a⁶+71a⁵+140a⁴−127a³−642a²−180a+584) − 32(25a⁶+154a⁵+314a⁴+144a³−464a²−544a+480)

C ≤ 0 does occur next to the string (for example a = −0.9, D = 15 to 19, sampled), which is why that paper needs eight points.
Theorem 2 does not need C or Q; Q was not computed and the paper's sign relation between them was not checked.

**Flavour matters.** The integrand with intercept m² also equals the critical-string tachyon integrand with internal momenta K_i,
K_i² = c, K_i·K_{i±1} = −c/2, other products 0 (a positive semidefinite, cyclic Gram matrix). There the legs are distinct, and the
mirror of (1,2,3) is not (4,5,6). So (K) really uses that all legs are the same self-conjugate φ.

**Corollary 3.** Fix m² > −1 and D. There is ε > 0 such that no system with positive level-2 states has six-point residues at levels
(a,2,b), a, b ∈ {0,1}, whose three-state scalar Gram matrix is within ε of the Koba-Nielsen one. In particular no unitary extension of the
r ≠ 0 amplitudes tends to the Koba-Nielsen amplitudes as r → 0. *Proof:* det G is continuous and negative. ∎
So the extensions of Theorem 1 at small r cannot be small deformations of the Koba-Nielsen ones.

**Proposition 4 (six is the minimum).** Let r = 0, −1 < m² ≤ 1/3, 3 ≤ D < D_c(m²). There is a system satisfying H whose four- and
five-point φ amplitudes are exactly the Koba-Nielsen ones.
*Proof.* First, all c_{n,j} with 0 ≤ j ≤ n are > 0: c_{n,n} and c_{n,n−1} ∝ g = c are positive, coefficients at D_c are ≥ 0, and the
connection formula to a strictly lower D has strictly positive weights on j, j+2, .... Hence every g_{n,j} ≠ 0. The residue of A_5 at
X_13 = level n is a polynomial of degree ≤ n in k = (p_1−p_2)/2. Split it into traceless parts and divide the spin-j part by g_{n,j}:
this defines A(Φ_{n,j}φφφ). The double residues define A(ΦφΦ') in the same way. Cyclic and reflection symmetry of A_5 make these
definitions agree on all pairs of compatible chords, and level-0 factorisation gives A(φφΦ) = g. Now run the proof of Theorem 1 with
these amplitudes and A_5 as given data. ∎
Level 2 is also needed: six-point residues at levels ≤ 1 are consistent for every m² ≥ −1 (arXiv:2312.07652).

## 3. Remark 5: the twisted half-ladder of arXiv:2609.28617

That paper sews (2,1) and (1,0) states on alternating sides and requires m_0m_4 − m_2² ≥ 0, finding −1/[8(D−3)²] at m² = 0.
- The middle factor of m_4 is Σ_i A(Φ_i φ σ)². Unitarity makes Σ_i A(Φ_i φ σ) A(Φ_i σ φ) = Σ_i |A(Φ_i φ σ)|² non-negative, because
  hermiticity gives A(Φσφ) = A(Φφσ)* (momenta reversed). The two agree only if all these couplings have the same twist parity as g_i. A hermitian term λ Tr(Φ^μ(φ∂_μσ − (∂_μφ)σ + σ∂_μφ − (∂_μσ)φ)) has the
  opposite twist parity for a vector Φ. It adds +λ² to the mirrored overlap and −λ² to the twisted one, so a unitary theory can violate the twisted inequality.
- For v = |φφ⟩ and u = |(1,0)φ⟩ on level-2 vectors: v·v = c, v·u = ce/2, u·u = c(e³+1)/(4e), while the twisted overlap is
  c(e³−1)/(4e). So u contains a twist-even part of positive norm c/(4e). The correct Gram determinant is **+c²/(4e)**; the twisted one is
  −c²/(4e). At m² = 0 these are ±1/8, and with that paper's normalisation the twisted value is its −1/[8(D−3)²].
- So that test does not exclude m² = 0. Theorem 2 does, with six points instead of eight and in every D ≥ 3.

## 4. Two extensions for r ≠ 0

### Five points with a high-energy bound

Write Y_X = X + m² for a planar variable. Let U_X be the standard dihedral variables of the disc with n marked points
(U_X + ∏_{Y crosses X} U_Y = 1) and Ω_n the Parke-Taylor form. For 0 ≤ w < 1 put b = 1 − √(1−w) and

    f_w(U) = U / (1 − b(1−U)),     A_{n,w} = ∫ Ω_n ∏_X f_w(U_X)^{Y_X},     A_n = ∫₀¹ r w^{r−1} A_{n,w} dw   (r > 0).

For −1 < r < 0 use A_n = A_{n,0} + ∫ r w^{r−1}(A_{n,w} − A_{n,0}) dw.

**Theorem 6.** Let m² > −1, g > 0, D ≥ 3 an integer, D < D_c(m², r), in the region of the parent theorems. Then
(a) A_4 is the family amplitude; (b) there is a system satisfying H1-H4 whose four- and five-point φ amplitudes are exactly A_4 and A_5;
(c) for Re Y_X > 0 in all five channels, A_5 is holomorphic, tends to 0 as any one |Im Y_X| → ∞ with the rest fixed, and for r > 0
|A_5(Y)| ≤ A_5(Re Y).

*Proof.*
1. *Four points.* Put z = f_w(U) for the t-channel. Then f_w(1−U) = (1−z)/(1−wz), because (1−b)² = 1−w, and dU/(U(1−U)) = dz/(z(1−z)).
   With P = −Y_s, the level-n residue at fixed w is the coefficient of zⁿ in (1−z)^{−1−P}(1−wz)^P. Averaging uses ⟨w^k⟩ = r/(r+k):
   the result is (1−z)^{−1−P} ₂F₁(−P, r; 1+r; z) = ₂F₁(1+P+r, 1; 1+r; z) by Euler's transformation, whose coefficients are
   (1+P+r)_n/(1+r)_n. The dispersion relation then gives (a).
2. *Boundaries.* f_w(0) = 0, f_w(1) = 1. At U_13 = 0 the crossing variables have U_24 = U_25 = 1 and U_14 + U_35 = 1, so the
   level-0 residue of A_{5,w} is A_{4,w}. It is **linear** in the average, so the level-0 residue of A_5 is A_4. The same holds for
   the other four channels, since U and Ω are dihedrally invariant and f_w is the same for all chords.
3. *Higher levels.* Use y = f_w(U_13), y' = f_w(U_14). The measure is dy dy'/(y(1−y)y'(1−y')), and u_24, u_25, u_35 are rational
   in y, y', b, analytic at y = 0, with u_24 = u_25 = 1 there. So the coefficient of yⁿ is a polynomial of degree ≤ n in (X_24, X_25), and
   the double residues are polynomials in b. Their averages exist: ⟨(1−b)^k⟩ = Γ(1+r)Γ(1+k/2)/Γ(1+r+k/2). At X_13 fixed, X_24 and
   X_25 are linear in k = (p_1−p_2)/2, so level n contains spins ≤ n only.
4. *Factorisation.* As in Proposition 4: all c_{n,j}, 0 ≤ j ≤ n, are strictly positive below D_c, since the two leading coefficients
   are (the second is ∝ g = 1+m²+2r > 0). Divide
   the spin-j part by g_{n,j} to define A(Φ_{n,j}φφφ), and the double residues by g_{n,j}g_{m,l} to define A(ΦφΦ').
   Dihedral symmetry makes these agree, and step 2 gives A(φφΦ) = g when one level is 0. Then run the proof of Theorem 1 with A_4, A_5
   as data.
5. *Bound.* 0 < f_w(U) ≤ 1 gives |A_{5,w}(Y)| ≤ A_{5,w}(Re Y). With ε = √(1−w), f_w(U) ≤ min(1, U/ε) ≤ (U/ε)^η for 0 < η ≤ 1, so
   A_{5,w}(Re Y) ≤ ε^{−5η} A_{5,0}(η,...,η) for η ≤ min Re Y; with 5η < 2 this is integrable over w. For r < 0, ∂_w log f_w is bounded near
   w = 0, so the subtracted integral converges. Decay is the Riemann-Lebesgue lemma. ∎

**Range.** g = 0 is excluded: there every second coefficient vanishes and the division in step 4 is not available.

**What it settles.** The statement "r ≠ 0 dies once five-point duality and good high-energy behaviour are required" is false. The r = 0
member of the construction is the Koba-Nielsen amplitude. A_5 is an example, not the unique one. The bound is in the region where all
Re Y_X > 0; no Regge limit at unphysical poles is claimed. At one fixed w the pole sum in X_13 without subtraction reproduces the
integral numerically (one point, 1000 levels, agreement 1·10⁻⁶ relative).

**Why this formula stops at six.** A_{n,w} is defined for all n, but at X_14 = level 0 the six-point residue is ⟨A_{4,w}A_{4,w}⟩, not
⟨A_{4,w}⟩⟨A_{4,w}⟩. A different average on the two sides is needed. Theorem 8 repairs this.

### Six points, all levels

**Theorem 8.** Let r ≥ 0 and m², D as in Theorem 6 (r = 0 included). There is a system satisfying H1-H4 with A_4, A_5 as in Theorem 6 and a six-point
amplitude A_6 that is holomorphic for Re Y_X > 0 (all nine channels) and tends to 0 when any one |Im Y_X| → ∞ with the others fixed. One
state per (level, spin) is enough, at level 2 as at every other level.

*Proof.* Notation: a, c, e are the U variables of 13, 14, 15; y, x, z the same after f_w. Then Ω = da dc de/[a c e(1−a)(1−c)(1−e)] and
U_24 = (1−a)/(1−ac), U_25 = (1−ac)/(1−ace), U_36 = (1−ce)/(1−ace), U_26 = 1−ace,
U_35 = (1−c)(1−ace)/((1−ac)(1−ce)), U_46 = (1−e)/(1−ce).
1. *Start.* Take A_6⁰ = ∫ r w^{r−1} A_{6,w} dw. Its level-0 residues on the six short chords (13, 24, ...) are A_5. On the three long chords
   (14, 25, 36) its residues are wrong from level 0 on.
2. *Target.* The residue of A_6 on 14 at level m must be D_m = Σ_j A(φφφΦ_{m,j}) A(Φ_{m,j}φφφ), known from A_5. It is positive by construction. Write
   it as an integral over (y, w_1; z, w_2) with **independent** averages on the two sides.
3. *Uniform expansion.* As functions of c, all zeros and poles of all u_X satisfy |c| ≥ 1: they are 1/a, 1/(ae), 1/(a(e+b(1−e))), (1−ab)/(a(1−b)), their mirror
   images, 1, and the roots of 1 − c[a+e+b(1−a)(1−e)] + ac²e, whose value at c = 1 is (1−a)(1−e)(1−b) ≥ 0 and whose root product is 1/(ae) ≥ 1. So the x-coefficients of
   log u_X are bounded uniformly in y, z, w. They also carry a factor σ_X: σ_24 = a, σ_46 = e, σ_25 = a(1−e), σ_26 = ae, σ_35 = (1−a)(1−e),
   σ_36 = (1−a)e. In D_m each p_1 comes with a factor a and each p_3 with 1−a, and mirrored on the right. So every power of Y_X in the
   x^m coefficients comes with a factor σ_X, where also σ_13 = 1−a, σ_15 = 1−e, and no variable has degree above m.
4. *Matching at the ends.* Let e_m be the integrand of D_m minus the x^m coefficient of the current amplitude (at Y_14 = −m). At y = 0, Y_13 = 0, averaging over w_1 gives e_m = 0 for every z
   and w_2, because Σ_j over spins just reassembles the five-point residue. The same holds at y = 1, z = 0, z = 1. This is the condition that the level-0
   residues on short chords stay equal to A_5.
5. *Correction.* Let κ(Z) = (1−e^{−Z})/Z, an entire function with κ(0) = 1 and |κ| ≤ min(1, 2/|Z|) for Re Z ≥ 0. Put

       T_m = ∫ dx/x · x^{Y_14+m} (1−x)^{p_m} ∫∫ [left and right measures and exponents] e_m · ∏_{X≠14} κ(x σ_X Y_X)^{m+1}.

   - On 14: no pole below level m, and residue exactly D_m minus the current one at level m.
   - On 25, 26, 35, 36: no poles at all. So the other long chords are not disturbed.
   - On 13, 24, 15, 46: level 0 is unchanged by step 4, since at y = 0 or 1 all σ_X are independent of w_1. At level n the residue has degree ≤ n in the crossing variables, since every
     Y_X that crosses 13 comes with a factor y, and similarly for the others.
   - Bound: |Y^d κ(xσY)^{m+1}| ≤ C (xσ)^{−d}, d ≤ m, is compensated by the factors x^m and σ^d in e_m. So T_m → 0 in each single variable.
6. *Sum.* Correct 14, 25, 36 (averaged over the dihedral group) at m = 0, 1, 2, .... Level m is final after step m. Since x^m(1−x)^{p} has maximum
   below (m/p)^m (for m = 0 no smallness is needed), p_m can be chosen so that the sum converges uniformly for |Y| ≤ R, for one Y_X running to infinity, and on compacta away from the poles.
7. *States.* Short-chord residues have degree ≤ n, so dividing by g_{n,j} ≠ 0 defines A(Φ_{n,j}φφφφ), as in Proposition 4. Then run Theorem 1 with A_4, A_5, A_6 as data. ∎

**Checks (`sixbound.py 1 2`).** Step 4, with the full spin sums at levels 1 and 2, holds exactly in rational arithmetic: r = 0, 1, 2, both ends, four random choices
of (m², D, all chords) each. Inside the interval e_m ≠ 0, so the correction is needed even at r = 0. The degree rule of step 5 (Y^j comes with
y^j) was checked at both levels for r = 0. The convergence and the bound are by hand only; no value of A_6 was computed.

**Meaning.**
- At level 2, where the Koba-Nielsen six-point function has a negative norm (Theorem 2), the target D_2 has one state per spin, all positive. The price is
  that A_6 is not a pure worldsheet integral of the usual form.
- r = 0 with m² > −1 is repaired in the same way as r ≠ 0. So this kind of condition does not separate the string from its neighbours at six points.
- The high-energy control is weaker than at five points: one variable at a time. When several variables grow together the construction only gives
  polynomial growth (for example Y_24·Y_46 at level 1, from the massive spin-1 projector). Theorem 9 removes this.

### Six points, joint bound

**Theorem 9.** In Theorem 8 the amplitude A_6 can be chosen so that in addition, for every δ > 0, |A_6(Y)| ≤ C_δ on the whole region Re Y_X ≥ δ, all nine
variables going to infinity in any way.

The growth to be removed starts at level 1: the massive spin-1 projector gives the residue on 14 a term Y_24·Y_46.

*Proof.* Only the lift in step 5 of Theorem 8 changes.
1. *Degree count.* Every monomial of e_m has total degree ≤ 2m in the eight variables. In D_m a power of k on either side is used up by one explicit
   Y, or by one contraction. A contraction p_a⊥·p_b⊥ = p_a·p_b − (P·p_a)(P·p_b)/P² has degree ≤ 2 and uses two powers of k. There are at most m powers on each side.
   The coefficients of the current amplitude satisfy the same bound, by induction. So the variables of a monomial can be
   grouped into at most m factors, each a pair Y_iY_j (i = j allowed) or a single Y_i, and each factor gets its own power of x.
2. *A bounded function of a pair.* Let g(ζ) = ζ∫ρ(t)dt/(t+ζ), ρ smooth with support in (1,2) and ∫ρ/t = 1. Then g(ζ) = ζ + O(ζ²), and g with all its derivatives is
   bounded on the plane cut along the negative axis. For Re Y, Re Y' > 0 the product YY' never meets that cut. So g(tYY') is bounded by one constant for
   all t ≥ 0.
3. *Making it entire.* A bounded holomorphic function on {Re Y_i > 0} is the Laplace transform of a distribution on s_i ≥ 0. Multiply that by ∏χ(s_i), χ smooth,
   compactly supported and 1 near [0,1]. The result is entire in every Y_i. It is a convolution with an integrable kernel, so it is still bounded on Re Y_i ≥ 0, uniformly in t.
   Its Taylor coefficients at t = 0 are unchanged, since they are transforms of derivatives of δ(s) at s = 0. It is smooth in t at t = 0, not analytic; that is enough for simple poles in the Mellin integrals.
4. *The lift.* Replace each monomial x^m ∏Y in T_m by the smoothed product of g(xσ_iσ_jY_iY_j) over pairs, xσ_iY_i-type factors 1−e^{−xσ_iY_i} for singles, the unused powers of x, and
   ∏_X e^{−xσ_XY_X}. For X = 13, 24, 15, 46 and a monomial containing Y_X, subtract the value at Y_X = 0; that value has zero Taylor series in x, so no residue changes.
   The poles, the level-m residue on 14, the degree rule at short chords and the matching at the ends (σ_X independent of w_1 at y = 0, 1, coefficient by coefficient in the
   monomials) are as in Theorem 8.
5. *Bound and sum.* The coefficient functions divided by their σ factors are bounded, so |T_m| ≤ B_m ∫dx/x x^δ(1−x)^{p_m} × (a convergent integral depending on δ), with B_m independent of all Y. The
   x-integral is of order p_m^{−δ}. Choose p_m so that the terms with m ≥ 1/δ sum to a finite number for each δ. The start A_6⁰ obeys |A_6⁰(Y)| ≤ A_6⁰(Re Y). In one variable alone the integral still tends to 0, by the Riemann-Lebesgue
   lemma, since every channel keeps an oscillating factor. ∎

**Checks (`jointbound.py`).** `degree`: total degree exactly 2 at level 1 and 4 at level 2 (r = 0, one random point each). `bound`: the lift of x·Y·Y' at level 1,
computed numerically: it agrees with xYY' to 3·10⁻³ at x = 10⁻³ and 3·10⁻⁴ at x = 10⁻⁴ at 16 points including the left half-plane, and stays below about 12.3 for |Im Y| ≤ 40, while
xYY' reaches 160 at x = 0.1. The full A_6 was not computed, and steps 4 and 5 are by hand only.

**What is not covered.** The region with some Re Y_X ≤ 0, which includes the physical Regge limits at timelike or positive fixed momentum transfer (leading trajectory, spin growth), and n ≥ 7. The bound is a bound on
size; nothing here says that A_6 has a single leading Regge trajectory or is determined by its poles. So the family members are not excluded, but they are not shown
to be a dual model with the usual Regge behaviour either.

### Regge behaviour

The leading trajectory is α(t) = t − m² = −Y_t. "Regge behaviour" can mean two things: (weak) A ~ s^α(t) wherever α(t) > −1, or (strict) A falls like
s^α(t) for all t, however negative α(t) is.

**Theorem 10 (four points).** For r > 0, fixed Y_t > 0 not an integer, and Y_s → +∞,

    A = Γ(Y_t)Γ(1−Y_t)Γ(1+r)/Γ(1+r−Y_t) · Y_s^{−Y_t}(1+o(1)) + r/((Y_t−1)Y_s) (1+o(1)).

So the weak form holds for every r and the strict form only for r = 0. In detail, if s·A → 0 for a single t with α(t) < −1, then r = 0.

*Proof.* With z = u_t, A = ∫ r w^{r−1}dw ∫dz z^{Y_t−1}(1−z)^{−1}((1−z)/(1−wz))^{Y_s}. The region z ~ 1/Y_s gives Γ(Y_t)⟨(1−w)^{−Y_t}⟩Y_s^{−Y_t},
continued in Y_t. The region 1−w ~ 1/Y_s gives (r/Y_s)∫z^{Y_t−2}dz, also continued. The poles of the two at Y_t = 1 cancel. For the last claim: when Y_t > 1 the coefficient of
1/Y_s is the sum of all residues, Σ_n (1−Y_t+r)_n/(1+r)_n = r/(Y_t−1) by Gauss's formula, which vanishes only at r = 0. ∎

**Prior work.** That only r = 0 is softer than every power is stated in arXiv:2406.02665, which uses it to single out the Veneziano amplitude. The conclusion is
therefore known. Only the explicit 1/Y_s coefficient and the sum rule may be new.

**Theorem 11 (five points).** Let A_5 be the amplitude of Theorem 6, r > 0, Y_24 = λη_1, Y_25 = λη_2 with η_i > 0, λ → +∞, and Y_13, Y_14, Y_35 fixed, Re Y_14, Re Y_35 > 0. For
Re Y_13 < 1, Y_13 ≠ 0, −1, −2, ..., (so on the physical side, at and beyond the poles)

    A_5 ~ λ^{−Y_13} Γ(Y_13) ⟨ ∫dv v^{Y_14−1}(1−v)^{Y_35−1}(1−wv)^{−Y_35} (α_24η_1 + α_25η_2)^{−Y_13} ⟩_w,
    α_24 = ε²(1−v)/(1−bv),   α_25 = ε³v/(1−bv),   ε = √(1−w) = 1−b.

*Proof.* At fixed v, u_24 and u_25 are of the form (1−y/ρ_1)/(1−y/ρ_2) with 1 ≤ ρ_1 ≤ ρ_2, so u_X ≤ e^{−α_X y} for 0 ≤ y ≤ 1. Exactly α_24 + α_25 = ε², so the integrand is below e^{−λε²y·min η}.
Rescale y by λ. For 0 < Re Y_13 < 1 the average ⟨ε^{−2Y_13}⟩ converges and dominated convergence gives the claim. For Re Y_13 ≤ 0 subtract Taylor terms at y = 0
first. ∎

So duality, factorisation and weak Regge behaviour with the right trajectory hold together at five points for r ≠ 0.

**Checks (`regge.py four`, `five`).** Four points: A over the sum of the two terms tends to 1, with error falling like 1/Y_s, for four (r, Y_t); the sum rule holds to 12 digits at one point. Five points, r = 1:
the ratio to the formula is 0.835, 0.920, 0.966, 0.986 at λ = 10², ..., 10⁵ for Y_13 = 0.5 (corrections of relative size about λ^{−1/2}, from the 1/λ term), and
0.975, ..., 0.99997 for Y_13 = −0.5.

**Consequence.** With the strict form, r ≠ 0 is out already at four points, and nothing from five or six points is needed. With the weak form, r ≠ 0 survives through five points, and for all n by Theorem 14. For r = 0 and m² > −1 strict
Regge behaviour holds at four points, and only the Koba-Nielsen form is excluded (Theorem 2).

### All n, joint bound

**Theorem 12.** Let m² > −1, r ≥ 0, and D ≥ 3 an integer at which the four-point amplitude A_4 is unitary. Then amplitudes A_n exist for all n (and for all words of external
states) with H1-H4, whose φφφφ member is exactly A_4, and for every n and δ > 0

    |A_n(Y)| ≤ C_{n,δ}   whenever Re Y_X ≥ δ for all chords X.

This contains the bounds of Theorems 8 and 9 with a shorter proof, and it does not use Theorem 6 or D < D_c strictly.

*Construction.* One function V(Y_s, Y_t; y_1, ..., y_4), a planar quartic vertex, where y_i = q_i² + m² is the off-shellness of leg i (0 for an external leg). Then

    A_n = Σ over dissections of the n-gon into triangles and quadrilaterals of ∏_{chords} 1/Y_X · ∏_{quadrilaterals} V.

These are tree graphs with a unit cubic vertex and the quartic vertex V.

*Conditions on V.* (a) Dihedrally symmetric, entire in the y_i, with simple poles only at Y_s = −m and Y_t = −m, m ≥ 1. (b) On shell V = A_4 − 1/Y_s − 1/Y_t. (c) The residue at Y_s = −m is

    N_m(Y_t; y) = Σ_j g²_{m,j} {k_L^j · k_R^j}, k_L = (q_1−q_2)/2, k_R = (q_3−q_4)/2, transverse to P, traceless part, P² = −(m²+m),

for **off-shell** legs too, and the same in the t-channel. (d) |V| ≤ C_δ for Re Y_s, Re Y_t ≥ δ, Re y_i ≥ 0.

*These suffice.* At Y_X = 0 the sum over dissections splits into a product. At Y_X = −m, m ≥ 1, only quadrilaterals with diagonal X contribute. By (c) each contributes a product of two φφΦ_{m,j}
vertices, g_{m,j}(z·k)^j, so the residue is Σ_j A_L A_R with A_L the sum over the triangles on one side, times their trees. This also defines the amplitudes with external Φ. The states are one Φ_{m,j} for each
g²_{m,j} > 0, with positive norm. Each A_n is a finite sum, so (d) gives the bound.

*V exists.*
1. N_m is a polynomial of total degree ≤ 2m in (Y_t, y), because k_L⊥·k_R⊥, k_L⊥² and k_R⊥² have degree ≤ 2 and N_m has at most m of the first kind, with a pair k_L⊥²k_R⊥² replacing two of them. On
   shell it is R_m.
2. By steps 1 to 3 of Theorem 9, each monomial of N_m has a lift L(x; Y_t, y): entire in (Y_t, y), smooth in x ∈ [0,1], with Taylor series x^m·(monomial) + higher orders, whose order-k coefficients are polynomials of degree ≤ 2k,
   and bounded for Re Y_t, Re y_i ≥ 0 uniformly in x.
3. V_s = Σ_{m≥1} ∫₀¹ dx x^{Y_s−1}(1−x)^{p_m} L_m, where L_m lifts N_m minus the x^m coefficient left by the earlier terms. The residue at −m is then N_m. The m-th term is
   at most B_m∫x^{δ−1}(1−x)^{p_m}dx = O(B_m p_m^{−δ}), so p_m can be chosen to make the sum converge with the bound, for every δ, and on compacta away from the poles. V_t is the image in the t-channel.
   Average over the dihedral group of the square.
4. E = A_4 − 1/Y_s − 1/Y_t − (V_s+V_t)|_{y=0} is entire in (Y_s, Y_t), since all residues cancel, and bounded for Re Y_s, Re Y_t ≥ δ, since A_4 is (step 5 of Theorem 6). Put V = V_s + V_t + E. ∎

**Checks (`allpoint.py`).** Exact arithmetic. For levels 1, 2, 3: N_m is R_m on shell, has degree 2, 4, 6, and equals the tensor contraction for explicit off-shell momenta (8 random configurations per level, all four
quadrilaterals of a hexagon). For n = 5, 6, 7, 8 and a test vertex: the dissection sum is dihedrally symmetric and factorises on every level-0 chord. The lifting (step 2) and the sum (step 3) are by
hand; the simplest lift was computed in `jointbound.py`.

**Generality.** Nothing special to the family is used. Any four-point amplitude with this spectrum, spins ≤ level, positive coefficients and this boundedness extends to all n. So factorisation, positivity and
boundedness on Re Y_X ≥ δ add **no** condition beyond four points.

**What it does not have.** φ enters as an elementary scalar. In the five-point Regge limit at fixed Y_13 > 0 the term V(Y_14, Y_35; Y_13)/Y_13 stays constant instead of falling like λ^{−Y_13}. So this
construction is not Regge-behaved for n ≥ 5. Theorem 14 repairs this.

### Six points, weak Regge behaviour

**Theorem 13.** Let r ≥ 0 and m², D as in Theorem 6. The six-point amplitude of Theorem 8 can be chosen so that it also has Regge behaviour in each of its nine channels: if the
chords crossing a are λη_X, η_X > 0 fixed, λ → +∞, and the other variables are fixed with positive real part, then for Re Y_a < 1, Y_a ≠ 0, −1, −2, ...,

    A_6 ~ λ^{−Y_a} β_a(Y, η),   β_a finite.

*Proof.* Theorem 8 with new lifts. Notation as there, with x for channel 14.
1. *Start.* For any chord a and any n, the crossing variables satisfy ∏_X f_w(U_X) ≤ e^{−ε²x}, ε = 1−b, x = f_w(U_a): indeed −log f_w(U) ≥ 1−f_w(U) ≥ ε(1−U), and
   Σ(1−U_X) ≥ 1−∏U_X = U_a ≥ εx. So ∏u_X^{λη_X} ≤ e^{−λε²x·min η}, and A_6⁰ has the claimed limit as in Theorem 11, with ⟨ε^{−2Y_a}⟩ finite for Re Y_a < 1 (its other factors cost only an arbitrarily small power of ε).
2. *Degree.* In e_m the chords crossing 14 (25, 26, 35, 36) appear with total degree ≤ m, the spin bound. The total degree in all chords is ≤ 2m. So the m factors of x can be given out with
   **at most one crossing variable each**, the remaining slots being filled by non-crossing variables.
3. *New lift.* Use the smoothed pair functions of Theorem 9 with this assignment, times

       (1−x)^{p_m} · exp(−P_m x Σ_{X crosses 14} σ_X Y_X).

   Since σ_25+σ_26+σ_35+σ_36 = a(1−e)+ae+(1−a)(1−e)+(1−a)e = 1, the exponential is at most e^{−P_m λx·min η} in the limit. It is entire, bounded by 1 on Re Y ≥ 0, and has the Taylor degrees required. At the
   ends y = 0, 1 it does not depend on w_1, so steps 4 and 5 of Theorem 8 still work.
4. *Channel 14.* |T_m| ≤ B_m ∫dx/x x^{Re Y_14}(λx)^m e^{−P_mλx min η} ≤ B_m Γ(m+Re Y_14) (P_m min η)^{−m−Re Y_14} λ^{−Re Y_14}, where B_m does not depend on P_m. (For Re Y_14 ≤ −m only the finitely many first terms
   need continuation, by Taylor subtraction.) Choosing P_m large makes the sum converge after division by λ^{−Y_14}. Each term has a limit in the variable ξ = λx.
5. *Channels 13, 24, 15, 46.* T_m contains the full factor u^{λη} of the left or right five-point function, bounded by e^{−ε²λy·min η}, and depends on y and λ through yλ, so it goes like λ^{−Y_a}. Its size is
   controlled by p_m, chosen after P_m.
6. *Channels 25, 26, 35, 36.* All of them cross 14, so Y_14 = λη and T_m contains ∫dx x^{λη−1}(1−x)^{p_m}. For every N, sup_{z≥1} z^N B(z, p+1) → 0 as p → ∞, so the sum over m is O(λ^{−N}): these corrections do not disturb
   the other channels. The same holds for the corrections attached to 25 and 36. ∎

**Checks (`regge6.py`).** `algebra`: the identity Σσ = 1; degree of e_m in the crossing chords is 0 and 1 at levels 1 and 2 (r = 0, one point each), below the allowed 1 and 2; the inequality of step 1 at 3000 random points
for each of n = 6, 7, 8. `limit`: A_{6,w} at w = 0.51 divided by its Regge formula in channel 14 is 1.112, 1.0099, 1.00098, 1.00010 at λ = 10, ..., 10⁴. The corrections T_m and their sum are by hand only.

**So weak Regge behaviour in single channels does not exclude r ≠ 0 at six points.** For several channels at once, and for all n, see Theorem 14.

### All n, weak Regge behaviour

**Theorem 14.** Let m² > −1, r ≥ 0, and D ≥ 3 an integer at which A_4 is unitary. Then amplitudes A_n exist for all n (and for all words of external states) with H1-H4, whose φφφφ member is
exactly A_4. For external φ, A_n also has the joint bound of Theorem 12 and Regge behaviour in every channel of every n: if the chords crossing a are λη_X, η_X > 0 fixed, λ → +∞, and the other variables are fixed
with positive real part, then for Re Y_a < 1, Y_a ≠ 0, −1, −2, ...,

    A_n = λ^{−Y_a} (β_a(Y, η) + o(1)),   β_a finite.

The same holds for several compatible channels a_1, ..., a_k at once, with 0 < Re Y_{a_i} < 1 and crossing variables of order ∏λ_i over the a_i they cross (the λ_i growing at power-related rates):
A_n = O(∏λ_i^{−Re Y_{a_i}}).

This contains Theorem 13 and needs neither D < D_c strictly, nor g > 0, nor an average over w.

*Building blocks.* χ is smooth, 1 near 0, supported in [0, 2/3].
1. *A flat decaying function.* k_N(ξ) = 1 − e^{−q} Σ_{i<N} q^i/i!, q = ξ^{−1/4}. On the plane cut along the negative axis |arg q| ≤ π/4, so k_N is bounded there, k_N = 1 + O(ξ^∞) at 0, and
   k_N = O(ξ^{−N/4}) at infinity. Multiplying by k_N(x·...) gives decay and changes no Taylor coefficient at x = 0. This replaces all matching of integrands.
2. *Smoothing.* Let K(Y) = ∫ρ(s)e^{−sY}ds with ρ real, smooth, compactly supported and 1 near 0. K is entire and Schwartz on every vertical line. For F holomorphic on Re Y > 0, with boundary values and at most polynomial growth, put
   F~(Y) = (1/2π)∫F(iτ)K(Y−iτ)dτ, which for Re Y ≥ 0 equals (1/2π)∫F(Y−iτ)K(iτ)dτ; in several variables, one kernel for each.
   (i) F~ is entire, and |F~| ≤ C_c sup|F| on Re Y ≥ −c, with C_c independent of F.
   (ii) Polynomials are unchanged, since ρ = 1 near 0. So if F_x = Σ_{j<M} x^j Q_j(Y) + O(x^M(1+|Y|)^{M'}) on Re Y ≥ 0 with polynomials Q_j, then F~_x has the same expansion, locally uniformly on all of C. This applies to k_N(xY) and k_N(xy²),
   because |k_N(ξ)−1| ≤ C_M|ξ|^M on the whole cut plane for every M; no half-integer powers of x appear.
   (iii) If F_x(Y) = f(xY), then at x = ξ/λ, Y = λη the second formula has the argument ξη − iξτ/λ. Its modulus is at least ξη, so a bound |f(ζ)| ≤ C min(1, |ζ|^{−a}) carries over to F~ uniformly in λ, and F~ → f(ξη).
   Its modulus is also at most ξη(1+|τ|/(λη)), and K has all moments, so |k_N~ − 1| ≤ C_M(ξη)^M uniformly for λη ≥ 1.
   Each integrand below is smoothed as one bounded product, jointly in all its crossing variables and all y_i. Values such as y_i = 0 are taken after smoothing.
3. *Dressed φ propagator.* p_b = ∫dx χ(x) x^{Y_b−1} ∏_{b'} k_N(xY_{b'}), over a set of partners b' crossing b; N = 8 is enough. Its only pole is Y_b = 0, with residue 1.
4. *Massive exchange.* P_b = Σ_{m≥1} ∫dx χ(P_m x) x^{Y_b−1} x^m N_m(Y_{b'}; y) k(P_m xY_{b'}) ∏_i k(P_m x y_i²), with one partner b', N_m the off-shell kernel of Theorem 12, y_1..y_4 the sides
   of the quadrilateral with diagonals b, b', and k = k_N with N = 4m+8. Give Y_{b'} weight 1 and y_i weight ½. Every monomial of N_m has weight ≤ m, since k_L⊥·k_R⊥ and k_L⊥², k_R⊥² have weight
   ≤ 1. On the support x ≤ 2/(3P_m), so each monomial of weight w is at most C_m (P_m^{−1})^{m−w} P_m^{−w} = C_m P_m^{−m}, C_m independent of P_m. So the m-th term is O(C_m P_m^{−m−δ}/δ) on Re ≥ δ. When all variables are at most R
   in modulus, keep x^m outside: the rest is at most C_m(R), independent of P_m since k is bounded and N_m a polynomial, so for m > R the m-th term is O(C_m(R)P_m^{−(m−R)}); the finitely many terms m ≤ R are continued by subtracting x^m N_m. Take P_m ≥ 2^m max(1, C_m, C_m(R), C'_m(R)) over the
   integers 1 ≤ R ≤ m−1, C'_m(R) being the constant of step 6. Then the sum converges on Re ≥ δ, with a uniform bound, and on compacta away from the poles. The poles are at Y_b = −m, m ≥ 1, with residue exactly N_m.
5. *Contact.* E(Y_s, Y_t) = A_4 − p(Y_s;Y_t) − p(Y_t;Y_s) − P(Y_s;Y_t) − P(Y_t;Y_s), with y = 0.

So the **four-point formula** is A_4 = p + p + P + P + E: two scalar exchanges, two massive exchanges, and a contact term, each separately well behaved.

6. *Properties of E.* It is entire: at Y_s = 0 and −m the residues 1 and N_m(Y_t; 0) = R_m cancel. It is bounded for Re Y_s, Re Y_t ≥ δ. For fixed Y_s with Re Y_s < 1, Y_s ≠ 0, −1, −2, ..., and Y_t = λ → +∞, E = cλ^{−Y_s} + o(λ^{−Y_s}):
   - *A_4.* Expanding (1−wz)^{−λ} in the integral of Theorem 10 gives A_4 = Σ_{k≥0} (r/(r+k)) Γ(Y_s+k)Γ(λ+k)/(k! Γ(Y_s+λ+k)) (only k = 0 at r = 0), for Re Y_s > 0 and then by continuation. The ratio Γ(λ+k)/Γ(Y_s+λ+k) is λ^{−Y_s}(1+o(1)) at fixed k and at most
     Cλ^{−Re Y_s}(1+k)^{max(0, −Re Y_s)}, so the k-th term is O(λ^{−Re Y_s}(1+k)^{max(Re Y_s, 0)−2}). This is summable for Re Y_s < 1, and dominated convergence applies.
   - *p(Y_s;Y_t) and P(Y_s;Y_t).* Substitute x = ξ/λ. For p use (iii). In the m-th term of P take a monomial x^m Y_t^α ∏y_i^{β_i} of weight w = α + ½Σβ_i ≤ m. With the shifts of (iii) it equals
     ξ^m (1−iτ/λ)^α λ^{−(m−w)} ∏((y_i−iτ_i)/√λ)^{β_i}. For λ ≥ max(1, |y_i|²) the smoothed integrand is therefore at most C ξ^m for P_mξ ≤ 1, as k is bounded, and at most C P_m^{−m−2}ξ^{−2} for P_mξ ≥ 1, as |k(ζ)| ≤ C|ζ|^{−m−2} and |1−iτ/λ| ≥ 1.
     Integrating against ξ^{Re Y_s−1}, for Re Y_s ≥ −R and m > R the m-th term is at most C'_m(R) P_m^{−(m+Re Y_s)}λ^{−Re Y_s}, summable by the choice of P_m. The finitely many terms m ≤ R are treated one by one: directly if m + Re Y_s > 0, otherwise by subtracting the Taylor term at ξ = 0,
     where the last bound in (iii), and its analogue for the m-th term, allow dominated convergence. The bounds are uniform for y_i in compact sets, so they also cover P_a with fixed sides y_i ≠ 0 below.
   - *p(Y_t;Y_s) and P(Y_t;Y_s)* are O((2/3)^λ), from the support of χ and the bound (i).

*The amplitudes.*

    A_n = Σ_S Σ_J ∏_{b∈J} P_b · ∏_{b∈S∖J} p_b · ∏_{quadrilaterals of S} E(its two diagonals).

S runs over the dissections of the n-gon into triangles and quadrilaterals. J ⊂ S contains chords with a triangle on both sides, and no triangle has two sides in J. The partners of b are the chords joining the two cells
next to b that cross b; they cross no other chord of S. In words: these are tree graphs with a φ³ vertex, φφΦ vertices and a φ⁴ contact term, and with dressed propagators.

*Factorisation.* At Y_a = 0 only graphs with a ∈ S∖J have a pole. The partners of any other b join vertices of the two cells next to b, which lie on one side of a, and the rule for J is a rule for each triangle, so the
sum is A_left·A_right. At Y_a = −m only a ∈ J has a pole. The residue N_m = Σ_j g²_{m,j}{k_L^j·k_R^j} holds off shell and splits into two φφΦ vertices, so the residue is
Σ_j A_L A_R, with A_L the sum over triangles on a times the trees on their other two sides. No other factor of the graph depends on Y_a, because the two triangles have no other side in J. For a word with
external Φ the amplitude is the same graph sum: each external Φ sits on a side of a triangle with vertex g_{m,j}(z·k)^j, that side counts as a member of J in the rule for triangles, and the other external sides have y = 0. Couplings with two or more Φ in one vertex are zero, and a word that admits
no such graph has amplitude zero. The argument above then applies unchanged, so H3 holds for all words, with one positive-norm state for each g²_{m,j} > 0. The bounds below are for external φ only: with external Φ the factors (z·k)^j grow.

*Joint bound.* A finite sum of products of bounded factors.

*Regge limit.* Take the graphs in three classes.
- S contains a. The partners of a are λη and the partners of the other chords do not cross a, so by step 6 p_a or P_a gives λ^{−Y_a} times a constant, up to o(λ^{−Re Y_a}), and the other factors do not depend on λ.
- S contains a chord crossing a. Its variable is λη, so its propagator is O((2/3)^{λη}), and the rest is bounded, by step 2(i) also when Y_a is a partner of that chord and Re Y_a ≤ 0.
- S does not contain a, and no chord of S crosses it. Then a is a diagonal of one quadrilateral, whose factor is E = c(λη)^{−Y_a} + o(λ^{−Re Y_a}). Dressed propagators next to
  that quadrilateral can have partners that cross a; they then tend to zero, at least as fast as λ^{−min(Re Y_b, 2)} up to a logarithm.

*Several channels.* All variables now have Re ≥ δ, so every factor is bounded. If a chord of S crosses some a_j, its propagator is O((2/3)^{cλ_j}), which beats every power of the λ_i because their rates are power-related. If no chord of S crosses any a_i, each a_i is in S or is the
diagonal of a quadrilateral of S. These are k different factors, since compatible chords cannot be the two diagonals of one quadrilateral. In the factor of a_i every variable crossing a_i is at least cλ_i, so by step 2(iii) or step 6 the factor is O(λ_i^{−Re Y_{a_i}}). Here Re Y_{a_i} > 0 is needed, since such a variable may also cross
other a_j and be much larger than λ_i. ∎

**Checks (`dressed.py`).** `rules`, exact arithmetic with test functions for p, P, E having the stated poles: for n = 4, 5, 6, 7 (5, 20, 104, 546 graphs) dihedral symmetry, factorisation at levels 0 and 1 on every chord, and the
partner property used in the Regge limit. `propagator`: p·λ^{Y} is constant from λ = 10² to 10¹⁴ at Y = 0.3 and 0.8, and k is flat at 0 along arg ξ = π/2 and at arg ξ ≈ π. `allpoint.py`: the weight of N_m is
1, 2, 3 at levels 1, 2, 3. The estimates of steps 2, 4 and 6 are by hand only.

**What this means.** For m² > −1, r ≠ 0 is consistent for every number of particles with exact factorisation, positive norms, a joint bound, and the leading trajectory wherever α(t) > −1. None of these, singly or together, selects the string
at tree level. What does select it inside the family is the strict form (Theorem 10), at four points.

**What it does not have.** The construction is built to satisfy the conditions; p, P_m and χ involve free choices, so A_n is far from unique for n ≥ 5. Not required and not claimed: a worldsheet-like integral with all channels in one
term, Regge behaviour with α(t) < −1, trajectories for external Φ legs, limits with a channel variable of Re Y ≤ 0 held fixed besides Y_a, or loops.

### Which uniqueness conditions fail

Three 2026 papers single out the string with stronger conditions. This section says which of them the amplitudes of Theorem 14 violate, and which of them no extension with r ≠ 0 can meet. The papers treat massless scalars (m² = 0); below, their conditions are read in the
variables Y = X + m², which at m² = 0 is their form.

**Pairing** (arXiv:2610.01101). Two crossing chords have poles Y_e = −a and Y_f = −d. Where the constants c_ij = Y_ij + Y_{i+1,j+1} − Y_{i,j+1} − Y_{i+1,j} joining an opposite pair of sides of their quadrilateral are integers ≤ 0 and the two poles meet,
the two residues must be equal. The value 0 is included. At n ≥ 5 the residues are taken first in the n−4 chords common to both triangulations, at fixed levels, one opposite pair is used at a time, and the remaining variables are generic. (The paper derives this from an absolutely convergent contour integral of the leading pole terms.)

**Theorem 24.** Let m² > −1, r > −1 and let A_4 be the family amplitude, with a positive-norm spectrum.
(a) A_4 satisfies four-point pairing for every r.
(b) Let A_5 satisfy H1-H4 with this A_4. If A_5 satisfies pairing for levels ≤ 2, then r = 0.
(c) The A_5 of Theorem 14 violates pairing already at levels (1,1), for every r ≥ 0, r = 0 included.
(d) The A_n of Theorem 14 satisfy the crossing-spin bound of that paper for all n, but A_5 violates its Regge condition (S38).

*Proof.* Write ρ_a(Y) = (1−Y+r)_a/(1+r)_a.

(a) ρ_a(a−k) = Γ(1+r+k)Γ(1+r)/(Γ(1+r+k−a)Γ(1+r+a)) is unchanged by a → k−a. (This is Eq. (8) of arXiv:2302.12263.)

(b) *Degrees.* By positivity a level-m state that couples to φφ has spin ≤ m, since deg ρ_m = m. At five points both chords of a triangulation cut off a pair φφ. With P = p_1+p_2 and Q = p_4+p_5 on shell, all invariants of P, Q, p_3 are constants, so the middle vertex adds no
dependence: the outer vertices give k_L^{j}, k_R^{j'} with j ≤ a, j' ≤ b, where k_L·Q and k_R·P are linear in Y_24 and Y_35 and k_L·k_R is linear in Y_24, Y_25, Y_35. So the residue R at (Y_13, Y_14) = (−a, −b) has total degree ≤ a in (Y_24, Y_25) and ≤ b in (Y_25, Y_35). Exact factorisation at level 0 gives
R = ρ_a(Y_24) for b = 0, with A(φφφ) = 1 after φ → −φ if needed. The same holds in the other four triangulations.
Write R_{2,1} = F(p, q, c) with p = Y_24, q = Y_35, c = p + q − Y_25. It has degree ≤ 1 in (q, c) and ≤ 2 in (p, c), so its coefficient of c is s(p) + 0·q, with s of degree ≤ 1.
- *First value of s(0).* At p = 0 flip 13 → 24 with 24 at level 0: F(0, q, c) = ρ_1(q − c), so s(0) = 1/(1+r).
- *Second value.* For d = 1, 2 and j = 0, 1, the flips 13 → 24, 14 → 25, 24 → 35 through levels 2, 1, d, d−j, 0 meet the pairing rule (single constants −(d+1), −(1−j), −j) and end on a level-0 residue, so F(−d, 0, −j) = ρ_{d−j}(−2) = ρ_2(−d+j) by (a).
  Hence s(−d) = ρ_2(−d) − ρ_2(−d+1) for d = 1, 2. Both sides are linear in d, so s(0) = ρ_2(0) − ρ_2(1) = 1 − r/(2+r) = 2/(2+r).

Equating, 2(1+r) = 2+r, so r = 0.

(c) In Theorem 14 no triangle has two sides in J, so R_{1,m} = 0 for all m ≥ 1. The flip 13 → 24 at p = 0 requires R_{1,1} = ρ_1(Y_25) ≠ 0.

(d) *Crossing-spin bound.* At a maximal residue only a chord b ∈ J brings dependence on chords that cross b, through N_m(Y_{b'}; y), of degree ≤ m; the partners of the other chords do not cross b.
*Regge condition.* (S38) bounds averages over complex circles and implies that Res_{Y_13=−1} A_5, at fixed Y_24, Y_35, c_24, is the sum of its poles in Y_14. By (c) that sum is ρ_1(Y_24)/Y_14, and this continues to all values of the other variables. But the residue also has a pole at Y_35 = 0, with residue ρ_1(Y_25), by factorisation. Contradiction. ∎

**The other two papers.** Both contain conditions that already fail at four points, for every r ≠ 0 and so for every extension.

| Condition | Paper | Family at r > 0 | Theorem 14 |
|---|---|---|---|
| Integer spectrum with simple poles | 2610.01101 | holds | holds |
| Partial-wave positivity | 2605.11084 | holds for D ≤ D_c | holds |
| Unsubtracted dispersion relation at small fixed t, for the amplitude divided by Y_s+Y_t | 2605.11084 | **fails**: extra pole at Y_s+Y_t = 0, by the missing zero below. A_4 itself has such a relation, for Y_t > 0 only | **fails** |
| Zero at Y_s + Y_t = 0 | 2605.11084, 2612.00152 | **fails** (Proposition 23, `GRH_NOTE.md`) | **fails** |
| Monodromy | 2605.11084 | **fails**: with the factor 1/(Y_s+Y_t) of their amplitude it needs the same zero | **fails** |
| Maximal exponential softness | 2612.00152 | **fails**: a power term r/(st), Eq. (16) of arXiv:2302.12263 | **fails** |
| Complete monotonicity | 2612.00152 | holds at four points, and at five for the A_5 of Theorem 6: both are integrals of ∏ f^Y with 0 < f ≤ 1 and positive weight | n ≥ 5 not decided |
| Crossing-spin bound | 2610.01101 | holds at n = 4, and at n = 5 for every extension; not automatic for n ≥ 6 | holds, all n |
| Pairing at four points | 2610.01101 | holds | holds |
| Pairing at five points | 2610.01101 | **fails for every extension**, at levels ≤ 2 | **fails**, at levels (1,1) |
| Complex Regge bound (S38) | 2610.01101 | not decided for other extensions | **fails** |

**What this means.** Inside the family, one added five-point condition, pairing at levels ≤ 2, selects the string, and without it Theorem 14 shows that every r ≥ 0 that is unitary at four points survives. Neither the Regge condition nor any level above 2 is needed. Unlike the zero, pairing is invisible at four points.
(b) is a short consequence of arXiv:2610.01101: its Eq. (13) leaves only t(1−Y)_a/a! + q as boundary residues, and ρ_a has that form only at r = 0. What is added here is that the degree bound follows from factorisation and positivity at five points, that levels ≤ 2 are enough,
and, through Theorem 14, that the condition cannot simply be dropped. A worldsheet reason is given in Theorem 25; none from causality or unitarity is known to us.

*Not in the table:* the second proof of 2605.11084 also uses a five-point splitting condition, and 2612.00152 assumes its zeros for all n.

**Checks (`pairing.py`).** Exact arithmetic, without using the proof of (b): with level-0 residues ρ_a, all five triangulations and all pairing equations as linear equations for the unknown residues, there is exactly one solution at levels ≤ 1 for r = −1/4, 0, 1/3, 1/2, 1,
and at levels ≤ 2 a solution (unique) for r = 0 and none for the other four values. A separate solve with r symbolic (`../independent/review2425/`) finds that every obstruction is a multiple of r/((1+r)(2+r)), so r = 0 is the only value above −1. (c) and (d) are by hand.

### A reason for pairing: no state in the crossed channel

arXiv:2610.01101 leaves open "What physical mechanism enforces ADR?", the condition pairing comes from. Factorisation, positivity, the joint bound and weak Regge behaviour cannot be the answer: Theorem 14's amplitudes have all four and violate pairing. Below, B(Y_13, Y_24) is A_4 (h = 0) or
the residue of A_5 at Y_14 = −h, and c = Y_13 + Y_24 + h, which is −2p_1·p_3. Legs 1 and 3 are not neighbours. At c = −K, (p_1+p_3)² gives the mass² 2m² − K.

**Theorem 25.**
(a) Let B = ∫₀¹ du u^{Y_13−1}(1−u)^{Y_24−1} Φ(u) with Φ a polynomial in u. At Y_13 = −a, Y_24 = −d the difference of the two residues is minus the residue of the integrand at u = ∞, the point where legs 1 and 3 meet. It is also, up to sign, the residue at c = h−a−d of the integral B_− over the
crossed range (−∞, 0), taken at generic Y_24 and then evaluated at Y_24 = −d.
(b) Let B be meromorphic with simple poles on Y_13 = −a and Y_24 = −d and no other pole through their intersections. Suppose B and two crossed functions B_−, B_+ (orders 213.. and 231..) obey the disc monodromy relations B + e^{±iπY_13}B_− + e^{∓iπ(Y_24+h)}B_+ = 0 (signs absorbed in B_±), and B_− has, at generic Y_24, no pole at c = −K for any integer K ≥ 0. Then B = 0 on each line c = −K, so pairing holds at every flip
locus of one constant. Assumed for all five cyclic positions, that is all that Theorem 24(b) uses.

*Proof.* (a) At integers the integrand is a rational form with poles only at 0, 1 and ∞, and its residues sum to zero. With x = −u, the crossed integral near ∞ is ∫dx x^{c−h−2}(x^N φ_0 + x^{N−1}φ_1 + …), whose poles in c have residues ∓φ_n(Y_24), the same coefficients at Y_24 = −d. The order matters: at Y_24 = −d from the start, the pole in c
collides with the one at Y_13 = −a, and already for Φ = 1, a = d = 0 the residue is 1 instead of 0.
(b) Subtracting the two relations gives sin(πY_13)B_− = ± sin(πY_24)B_+, and then B = ± B_− sin(πc)/sin(πY_24). At c = −K the numerator vanishes and B_− is finite, so B = 0. On that line, near a collision, B is a double-pole term plus a simple pole whose coefficient is the difference of the two residues. Both must vanish, so the residues are equal. ∎

**Reading.** Pairing fails at a collision exactly when B_− has a pole at c = −K, K ≥ 0, whose residue does not vanish there. Such a pole would be a state of mass² 2m² − K exchanged between the non-neighbouring legs 1 and 3. For −1 ≤ m² < 0 it would be lighter than φ, the lightest state there is. For 0 < m² ≤ 1/3
none of these values is in the spectrum m² + n either. So the condition reads: *exchanging neighbours costs only a phase, and the crossed function has no state with mass² 2m² − K.*
This does not say that B_− has the known spectrum. For the string B_− ∝ Γ(Y_13)Γ(1−c)/Γ(1−Y_24), with poles at mass² 2m²+1, 2m²+2, ..., which lie in m² + n only for integer m². At m² = 0 it is not the ordered amplitude A(2134) either, since it has no φ pole at c = 0. So B_− is an auxiliary function there, and the case K = 0 is an extra input.
The satellite term B(Y_13+1, Y_24+1) shows the mechanism: it breaks pairing only at levels (1,0) and (0,1). Its crossed function has two forbidden poles: at K = 1, a tachyon at m² = 0, which causes both failures, and at K = 0 with residue ∝ Y_24, which vanishes at the collision (0,0).

**Limits.**
- *It overshoots.* At h = 0, (b) gives the zero of Proposition 23, so r = 0 follows already at four points. These assumptions therefore explain pairing for the string, but not why the family passes four-point pairing for every r. In Eq. (18) of arXiv:2302.12263 Φ also depends on Y_24.
- *It is not derived from basic principles.* The phase rule is a worldsheet property. We know of no argument for it from causality or unitarity.
- *Excluding only tachyons (K ≥ 1) also works at m² = 0 in all cases tested, but later.* With the loci of one constant, r = 1/2 is consistent at levels ≤ 3 and contradictory at levels ≤ 4; r = −1/4, 1/3, 1, 2 are contradictory there too, and r = 0 is consistent. With both kinds of loci the contradiction comes at levels ≤ 3, for seven values r ≠ 0.
  With K = 0 included it comes at level 2. This is a computation at single values of r, not a proof for all r.

**A route that gives less: no resonance in the fixed powers.** Assume R_a(Y) has an expansion Σ_j C_j(Y) a^{−Y−j} at large a. In A at large Y_s, the term with j = d+n, n ≥ 1, has a pole at Y_t = −d multiplying Y_s^{−n}. A residue must be a polynomial, so the pole has to cancel against a fixed power Y_s^{−n}. If the coefficients of the fixed
powers have no resonance poles, then C_{d+n}(−d) = 0, which is pairing up to corrections smaller than every power of 1/a. For r ≠ 0 the leading fixed power r/((Y_t−1)Y_s) has no pole at a resonance, so the family is allowed. But satellites also pass and still break pairing at low levels, so this cannot give Theorem 24.

**Prior work.** For the string itself, Appendix VI of arXiv:2610.01101 proves pairing with this contour and notes that nothing is singular where groups I and K meet. arXiv:2610.31197 shows by monodromy that string amplitudes on such integer loci are sums of crossed-channel residues, and vanish when no physical state is selected. What we did not
find in either is the use of this as a spectral condition on a general amplitude, with failures of pairing identified with crossed-channel states. The search was not exhaustive.

**Checks (`pairing.py`).** (a) exactly for Φ = 1, a satellite and the string's level-1 residue at five points, whose only failure at levels ≤ 4 is at a = d = 0, c = 1, where K ≥ 0 does not apply; the two cases K ≥ 0 and K ≥ 1 by the linear solve, with loci of one constant. The crossed residues in (a), the algebra of (b) and the solve with both kinds of loci are in `../independent/review2425/`. The rest is by hand.

### Pairing and unitarity single out the bosonic string

Theorems 24 and 25 stay inside the family. Here no four-point function is given.

**Hypotheses (P).**
- P1. H1-H4 for real m², with A(φφφ) ≠ 0 and φ one self-conjugate scalar. The poles are at X_ij = −(m²+n), n ≥ 0, and φ is the only state at level 0. States may be degenerate and of any symmetry type. A massless level has transverse
  states and gauge-invariant couplings. A level with m² + n < 0 has only scalars (no spinning tachyons, the only finite-dimensional unitary choice).
  All couplings are built from the metric and momenta (no ε tensor).
- P2. A level-n state is a tensor with at most n indices.
- P3. Residue pairing (Theorem 24) for the maximal residues of A_6 with every level ≤ 2 and total level ≤ 5. It is imposed on the functions of independent X_ij of H2, also in D = 3 and 4, where six-particle kinematics does not reach all of them. Factorisation (H3) is taken to hold for those functions too.

No high-energy condition, dispersion relation, zero, monodromy or four-point formula is assumed.

**Theorem 26.** Let D ≥ 3 be an integer. Under (P) exactly one of these holds.
(a) *Scalar tower.* Every maximal residue of A_4, A_5, A_6 at levels covered by P3 equals the one at level 0. In units A(φφφ) = 1 all are 1, and only scalars are exchanged there.
(b) *String.* m² = −1, D ≤ 26, and these residues are those of the bosonic string's tachyon amplitudes.
If pairing holds for all n ≥ 5 and all levels, the same alternative holds for every maximal residue of every A_n.
So if a state of spin ≥ 1 is exchanged in one of the residues covered by P3, for example in A_4 at level 1 or 2, only (b) is left.

*Proof.* Rescale A_n → g^{2−n}A_n so that A(φφφ) = 1. Write s_a(Y) = (1−Y)_a/a!.
1. *Degree bound.* Cut a chord e at level n. The residue is L·R, a contraction of at most n indices, by P2. L and R are built from the metric and the momenta on their own side, and the projector adds only the metric and P_e, with P_e² fixed.
   Products of two momenta on the same side involve no chord that crosses e. A product p_a·p_b across the cut is a sum of at most four X_ij, so it has degree ≤ 1 in the chords crossing e. Hence the total degree in those chords is ≤ n. This holds for every e of
   the triangulation at once. For massless states of rank ≤ 2, all that P3 needs, L and R are conserved and the projector becomes contractions and traces, with the same count. For higher rank, write the transverse metric with a null reference vector q taken from the span of the momenta on one side of the cut (a side with at least three legs; at n = 4 both sides are conserved). P_e·q then involves no chord that crosses e,
   each index still costs degree ≤ 1, and independence of q makes the result a polynomial. This is the crossing-spin bound of arXiv:2610.01101.
   That paper says it is "motivated, but not implied" by a spin bound, and does not assume factorisation. Here it is implied because H3 makes the residue a sum over states, P2 bounds the number of indices rather than the spin, and ε tensors are excluded.
   At a level with m²+n < 0 the degree is 0, by P1.
2. *Classification.* arXiv:2610.01101 (its Eq. S34) proves that pairing and this bound leave R_6 = t R_6^KN + q, with constants t and q common to all levels and triangulations. R^KN is the Koba-Nielsen residue as a function of the Y_ij, so m² does not enter: with Y_ij = X_ij + m², Y_{i,i+1} = 0 and
   −2p_i·p_j = c_ij(Y) for non-neighbours, as in the massless case treated there. That proof uses pairing at all levels.
   For the finite set of levels in P3 the statement is computer-assisted: an exact linear solve leaves a two-dimensional space (Checks), and R^KN and the constant both lie in it.
3. *Factorisation fixes t and q.* Cut A_6 at Y_14 = 0, Y_13 = −a, Y_15 = −b. With ρ_a the residue of A_4,

       ρ_a(Y_24) ρ_b(Y_46) = t s_a(Y_24) s_b(Y_46) + q.

   At a = b = 0, t + q = 1. At b = 0, ρ_a = t s_a + q. At a = b = 1, comparing the coefficient of Y_24, t(t+q−Y_46 t) = t(1−Y_46), so t² = t. Hence (t,q) = (0,1) or (1,0). A_5 is the residue of A_6 at Y_15 = 0, so it follows the same case.
4. *Case t = 0.* All residues are 1. The states made by joining φ's at a given level then have equal mutual products, so they are one and the same vector, a scalar of norm 1. Under P3 alone this leaves out the norm of |(2,0)φ⟩ at level 2, which sits at levels (2,2,2), total 6. With pairing at all levels nothing is left out. This is (a).
5. *Case t = 1.* Now ρ_1 = 1 − Y_24 is not constant.
   - m² < −1: level 1 is tachyonic, so ρ_1 would have degree 0 by step 1. Contradiction.
   - m² > −1: the residues at Y_14 = −2 and Y_13, Y_15 ∈ {0, −1} are the Koba-Nielsen ones, which is (K). Theorem 2 gives a state of norm −(3+2m²)/[2(2+m²)²]. Contradiction.
   - m² = −1: the spin-0 part of ρ_2 is (26−D)/[8(D−1)] ≥ 0, so D ≤ 26.
6. *All n.* Eq. S34 gives R_n = t_n R_n^KN + q_n for every n ≥ 5. Setting an ear chord to level 0 turns R_n into R_{n−1} and R_n^KN into R_{n−1}^KN, so t_n = t_{n−1} and q_n = q_{n−1}. ∎

**Both cases occur.** (b): for D ≤ 26 the no-ghost theorem gives positive norms, oscillator states at level n have at most n indices, and pairing holds (Appendix VI of arXiv:2610.01101). (a): Tr Φ³ theory with Φ = Σ_n φ_n, masses² m² + n and one common coupling, has these
maximal residues. In it the coupling to all levels makes the pole sums diverge; they need subtractions, which maximal residues do not see.

**Corollary 27.**
(a) Under (P), if pairing holds for all n and all levels and a state of spin ≥ 1 is exchanged as in Theorem 26, then the states obtained by sewing φ's with on-shell cubic couplings, and the three-point couplings among them, are those of the bosonic string up to a change of basis.
*Reason:* maximal residues are the inner products of these states, and a positive form fixes the space and the couplings up to isometry. Different representations are separated by averaging over the little group, and couplings of three excited states are read from triangulations with three trees joined at a central triangle. States that φ's reach only through contact-type terms are not covered.
(b) The unique massless solution of arXiv:2610.01101 (m² = 0) has a state of norm −3/8 at level 2, seen at six points, if its scalar is a single self-conjugate particle. That paper does not impose unitarity. That intercept 0 is not unitary is already the conclusion of arXiv:2609.28617, by an eight-point test questioned in section 3; what is added is the six-point route. With several flavours, as for scalars that descend from gluons, Theorem 2 does not apply and there is no conflict.

**Is each hypothesis needed?**

| Dropped | What appears |
|---|---|
| Pairing (P3) | Theorem 14: every m² > −1, r ≥ 0 that is unitary at four points |
| Six points (five-point pairing only) | R_5 = t R_5^KN + 1 − t survives for every 0 < t < 1, wherever Koba-Nielsen is unitary at five points: take the string's states with couplings to φφ scaled by √t next to the scalar tower scaled by √(1−t) |
| Rank ≤ level (P2) | Products of paired residues are paired. At m² = −1, D ≤ 26, the squares (R^KN)² factorise on tensor products of the string's levels, with positive norms and ranks up to 2n. This is shown for the maximal residues only; that full amplitudes with these residues exist, massless rank-2 states included, is not |
| Positivity | Koba-Nielsen for every m² ≥ −1 and every D (for m² < −1 too if tachyons with spin are allowed) |

**What is new here and what is not.** The classification in step 2 is that of arXiv:2610.01101. D ≤ 26 at m² = −1 is classical, and that unitarity selects m² = −1 *within* the Koba-Nielsen amplitudes is known from arXiv:2609.28617 (eight points) and arXiv:2603.04485 (minimal degeneracy, seven points).
New, as far as we found, is the combination: neither the Koba-Nielsen form nor the mass is assumed, factorisation replaces that paper's Regge condition for the residues, the crossing-spin bound follows from P2, and the intercept and the bound on D come out.

**Limits.**
- *Pairing is a strong assumption* and has no known origin in causality or unitarity (Theorem 25). The theorem moves the question "why strings?" to "why pairing?".
- The evenly spaced spectrum is assumed; Theorem 28 derives it from a pairing rule for general masses.
- It fixes maximal residues, not the full amplitudes: functions without maximal residues, such as contact terms, stay free. With that paper's complex Regge condition (S38), the A_n are the Koba-Nielsen amplitudes and case (a) is excluded.
- It rests on Theorem 2, which was refereed together with it (section 6).

**Checks (`uniqueness.py`).** All pairing equations at five and six points, with every triangulation, both kinds of loci and unknown polynomials obeying the degree bound, for dihedrally symmetric residues (H4). Every level ≤ 2, total level ≤ 4 (n = 5) and ≤ 5 (n = 6, 509 unknowns). The equations are random instances modulo a prime.
Fewer equations or a prime can only enlarge the solution space, so its dimension there bounds the true one from above. The random points lift to rational ones because all minors of the linear conditions are ≤ 2⁹, far below the prime. The dimension is 2 for two primes, and the space is spanned by the constant and the Koba-Nielsen residues on the fan triangulation (that the latter solve all equations is Appendix VI of arXiv:2610.01101). This does not use the proof in arXiv:2610.01101.
Steps 1 and 3 to 6 are by hand. Theorem 2 is checked by two routes in `sixpoint.py` (`gram`, `direct`).

### The level spectrum from pairing

Theorem 26 assumed evenly spaced levels. Here the masses are unknown.

**Hypotheses (S).** P1 and P2 of Theorem 26 at five points (so a massless level is allowed), except that the poles are now at Y_ij = −μ_n in every channel, 0 = μ_0 < μ_1 < μ_2 < ..., infinitely many. Units: μ_1 = 1. A maximal residue at level n has degree ≤ n in the chords crossing its chord, which follows from P2 as in Theorem 26, step 1.
Pairing at five points: at Y_13 = −μ_a, Y_24 = −μ_d on a pole Y_14 = −μ_h, the two residues agree. There c = −2p_1·p_3 = μ_h − μ_a − μ_d. For general masses c is not an integer, so "c a non-positive integer" has to be replaced by something, and this is a choice. Two rules:
- *index rule:* pairing whenever a + d ≥ h;
- *sign rule:* pairing whenever c ≤ 0. For evenly spaced levels the two agree, and both are the original rule.

Let 1 − tY be the residue of A_4 at level 1, with A(φφφ) = 1 (its value 1 at Y = 0 is four-point pairing between levels 1 and 0). So t = 0 means that φφ exchanges no vector at level 1.

**Theorem 28.** Under (S) with t ≠ 0:
(a) The index rule forces μ_n = 1 + q + ... + q^{n−1} for all n, with q = μ_2 − 1. This is the Coon spectrum.
(b) The sign rule, if no gap is larger than the first (μ_{n+1} − μ_n ≤ μ_1), forces **μ_n = n**.
For t = 0, under the hypotheses of (a) or of (b), every residue of A_4 is 1, only scalars are exchanged between φφ, and the masses stay free. (With the sign rule and no gap condition this fails: masses 0, 1, 5 allow the level-2 residue 1 + cY(Y+1).)

*Proof.* Write R_ah for the residue at Y_13 = −μ_a, Y_14 = −μ_h, and

    R_1h = A_h(Y_35) + B_h(Y_35) Y_24 + C_h(Y_35) Y_25,   deg A_h, B_h ≤ h,  deg C_h ≤ h−1,   g_h(Y) = residue of A_4 at level h.

This form is the degree bound. So B_0 = −t, C_0 = 0. The other residues follow from the dihedral symmetry.
1. *Flip 14 ↔ 35 at Y_13 = −1.* B_h(−μ_f) = C_f(−μ_h) for (h,f) ≠ (0,0).
2. *Flip 13 ↔ 24 at Y_14 = −μ_h, d ∈ {h−1, h}, then 14 ↔ 25 at level e of Y_25.* At e = 0 the chord 25 removes all dependence on 13 and 14, so A_h − μ_d B_h = g_d. At e = 1 it gives C_h − C_d = g_d − A_d + μ_h B_d.
   With A_d − μ_d B_d = g_d, this is C_h = C_{h−1} + (μ_h − μ_{h−1}) B_{h−1}.
3. *Levels 1 and 2.* C_1 = −t. B_1 has degree 1 and values 0, −t at Y = 0, −1, so B_1 = tY. Then C_2 = −t + tqY. B_2 has degree 2 and is fixed by its values at 0, −1, −μ_2: B_2(−x) = −t x(1 + qx)/(1 + q).
4. *All levels.* Put Y = −μ_2 in step 2 and use step 1: B_2(−μ_n) − B_2(−μ_{n−1}) = (μ_n − μ_{n−1}) C_2(−μ_{n−1}). The difference of the two sides is

       q t (μ_n − μ_{n−1}) (1 + qμ_{n−1} − μ_n)/(1 + q) = 0,

   and q > 0, so μ_n = 1 + q μ_{n−1}.
5. *Which collisions were used.* Only (a,d;h) = (1,h−1;h), where a + d = h and c = μ_h − μ_{h−1} − 1, and collisions where c ≤ 0 is automatic. So (a) holds, and under the gap condition the same argument works with the sign rule, with q ≤ 1.
6. *q < 1.* For large h, 1 + μ_{h−2} − μ_h = 1 − q^{h−2} − q^{h−1} ≥ 0, so the sign rule also covers (1,h−2;h). Then step 2 at e = 0 holds for d = h−2 and h−1, both for A_h, B_h and for A_{h−1}, B_{h−1}. Subtracting gives B_h = B_{h−1}. At Y = −μ_2 this reads C_2(−μ_h) = C_2(−μ_{h−1}), which is false since C_2 has slope tq. So q = 1.
For t = 0, steps 1 and 2 give B_h = C_h = 0 level by level, so g_d = g_{d−1} = 1. ∎

**Corollary 29.** In Theorem 26 replace "poles at −(m²+n)" by masses² m² + κμ_n with unknown κ > 0 and 0 = μ_0 < μ_1 = 1 < μ_2 < ..., infinitely many, no gap larger than the first. Read P3 with the sign rule, and add five-point pairing by the sign rule at all levels. If φφ exchanges a vector at the first level, then the levels are evenly spaced, m² = −κ, D ≤ 26, and the residues of Theorem 26 are those of the bosonic string.
So the spacing, the mass and the bound on D are all output.

**What the Coon solutions are.** The index rule is not empty for q ≠ 1. Take the double residues of the five-point Baker-Coon-Romans amplitude (arXiv:2311.04130, Eq. 3.5) and drop a factor q^n for each level n. At q = 2, 3/2, 1/2 and levels ≤ 4 they agree at a collision *exactly* when a + d ≥ h. The amplitude itself keeps the factors, so for q ≠ 1 its own residues pair only up to q^{a−d}.
At q > 1 the four-point Coon amplitude is known to break unitarity; at q < 1 its five-point continuation is known to lose factorisation (same paper).

**What is new and what is not.** The Coon spectrum is from 1969. It has been found before from an ansatz for the residues (arXiv:2210.12163), and arXiv:2302.12263 starts from it. What we did not find is a derivation from pairing with free masses, or the all-level step 4. The search was not exhaustive.

**Limits.**
- *The rule is a choice.* The sign rule reads "legs 1 and 3 have 2p_1·p_3 ≥ 0". At evenly spaced levels it is implied by the original one, but it asks for more at other masses, including non-integer c. A reader who only accepts integer c gets no theorem for general masses.
- *The gap condition is used.* Without it (b) is false at five points: for every q > 1 the Coon spectrum obeys the sign rule at all levels, because μ_h ≤ μ_a + μ_d then implies a + d ≥ h. Only unitarity excludes it. For closed strings the picture is different (Theorem 31).
- Pairing is still an assumption (next section).

**Checks.** Lean: steps 3 to 6 from the relations of steps 1 and 2 (`PairingData.mass_step`, `coon`, `evenly_spaced` in `../lean/Spectrum.lean`). Those relations are by hand. `spectrum.py` solves the full five-point equations without them, for ten lists of masses and both rules, and gives the outcome above each time, including lists that must fail.

### What pairing means on the worldsheet

Put particle i at the point z_i of the boundary. For the bosonic string, when 1 and 3 meet their operators behave as V_1(z_1)V_3(z_3) ~ (z_1 − z_3)^{2p_1·p_3} × (integer powers ≥ 0). With 2p_1·p_3 = −c = K a non-negative integer this has no singular term and no branch cut.
- On the pole of chord 13, particle 2 has been absorbed by 1, and on the pole of chord 24 by 3. The two residues are contour integrals of z_2 around z_1 and around z_3.
- For integer exponents the integrand is single-valued, so its residues in u add to zero. If nothing sits at infinity, the residue at u = 0 is minus the one at u = 1. The pole in the second channel is read off in v = 1 − u, and dv = −du gives the second minus sign. So the two residues agree.
- If 1 and 3 do have a singular term when they meet (K < 0), its residue is exactly the mismatch. That is Theorem 25(a).

In one sentence: **pairing says that nothing singular happens when two non-neighbouring particles meet with 2p_1·p_3 = 0, 1, 2, ..., so particle 2 cannot tell which of them it joined first.** Commuting operators alone would not be enough: they allow negative integers too, where pairing fails.
This explains pairing for strings. It is not a derivation from causality or unitarity, and Theorem 14 shows that factorisation, positivity and weak Regge behaviour do not imply it.
For m² ≠ −1 the Koba-Nielsen integrand is not a product of such operators, but the contour argument uses only the integrand and still holds.
For Neveu-Schwarz amplitudes the operators can have an extra term p_1·p_3/(z_1 − z_3). At K = 0 its coefficient vanishes and for K ≥ 1 it is not singular, so the argument goes through; it was checked at six points (next section).

### Superstring-type amplitudes

The analogue of the tachyon amplitude for the superstring is the Neveu-Schwarz (NS) amplitude. Its scalar φ couples only in even numbers, and the lowest state exchanged between φφ is a vector.
We free its mass, as Koba-Nielsen with general m² does for the bosonic string.

**Definition.** Even chords (two or four particles) have poles at masses² m² + ½, m² + 3/2, ..., labelled n = 1, 2, .... Odd chords (three particles) have poles at m² + h, h ≥ 0, with φ at h = 0. Put Z = X + m² on odd chords and Z = X + m² − ½ on even ones, so the poles are at Z = −h and Z = −n.
A_6 is the NS six-point integral, written in the Z's: ∏ z_ij^{−c_ij} times the Pfaffian of c_ij/z_ij, with
c_{i,i+1} = −Z_{i,i+2}, c_{i,i+2} = Z_{i,i+2} + Z_{i+1,i+3} − Z_{i,i+3} + 1, c_{i,i+3} = Z_{i,i+3} + Z_{i+1,i+4} − Z_{i,i+4} − Z_{i+1,i+3} − 1. With z_1, z_5, z_6 at 0, 1, ∞ the Pfaffian is that of the 4×4 block of 2, 3, 4, 5. At m² = −½ it is the NS tachyon amplitude. At four points it is the Lovelace-Shapiro form Γ(1+Z_13)Γ(1+Z_24)/Γ(1+Z_13+Z_24), up to a constant.

**Theorem 30.**
(a) These residues pair at six points on the loci tested (Z_13, Z_24 ≤ level 3, Z_14 ≤ level 2, Z_15 ≤ level 2): the two residues agree exactly when c_13 is an integer ≤ 0. No extra sign appears.
(b) Let φ be one self-conjugate scalar and D ≥ 3. If the residues of A_4 at levels 1 and 2, and of A_6 at Z_14 = −2 with Z_13 = −1 and Z_15 = −1 or Z_46 = −1, come from positive norms, and no tachyon has spin, then **m² = −½ and D ≤ 10**.

*Proof of (b).* The residue of A_4 at n = 1 is −Z_24, up to a positive constant. It contains a vector of mass² m² + ½, so m² ≥ −½.
Let m² > −½. Take the states |A⟩ = |(φφ)φ⟩ and |B⟩ = |φ(φφ)⟩, mirror images of each other, with φφ at its first level and the whole at level h = 2. Work in the rest frame, with a the momentum of the single φ and b = p_1 − p_2 for the pair, and let |·,1⟩, |·,u⟩ be the parts of the spin-0 projection of order 0 and 1 in u = a·b. Then

    y = |A,1⟩ − a²|A,u⟩ − |B,1⟩ + a²|B,u⟩   has   ⟨y,y⟩ = −(1+2m²)³ (3+2m²) / [4 (5+2m²)²] < 0,

for every D, in the normalisation of the definition. For m² > 1/6 the momenta are not real, but the vectors are defined by the coefficients of the residue as a polynomial in u, and the level-2 state space is still a positive one. That is a contradiction, so m² = −½. There the residue of A_4 at n = 2 is proportional to Z(Z−1) = (9x² − 1)/4 in the scattering cosine x, and its spin-0 part ∝ 9/(D−1) − 1 gives D ≤ 10. ∎

The case m² = −½, D ≤ 10 does occur: it is the NS string, ghost-free by the classical theorem. The norm vanishes there, as it must.

**What is new and what is not.** That this model needs m² = −½ and D ≤ 10 to be ghost-free is the classical picture of the 1970s. For m² = 0 in D = 4, arXiv:2002.05419 already finds that the full six-pion amplitude has ghosts. What we did not find is one explicit negative norm, at six points, for all m² > −½ and all D. The search was not exhaustive.
That paper also shows that a *flavour-ordered* six-pion amplitude can be unitary at m² = 0, with distinct internal momenta on the legs. As for Theorem 2, the result here uses that all legs are the same φ.

**What does not carry over.** Theorem 26 derived the bosonic residues from pairing. Here we could not. NS states at level h can have up to 2h indices (antisymmetric pairs), so the degree bound is weaker. With it, an exploratory solve up to total level 6 leaves five independent solutions on the residues of total level ≤ 4, not two. So Theorem 30 is a statement inside the NS family,
and "pairing plus unitarity gives the superstring" is open. Amplitudes with massless external states are treated in Theorem 33.

**Checks (`superstring.py`).** (a) with exact numbers at random points. The norm in (b) exactly at 60 values of m² and D = 3, 4, 10, 26. The norm is a rational function of m² whose degree, counted by hand, is below 60, and it depends on D through three functions only, so this fixes it for all m² and D.

### Closed strings

Closed-string amplitudes have no ordering: they are symmetric under all permutations of the legs, and a level-n state can carry 2n indices. Here Y_S = P_S² + m² for a set S of legs, κ = −m² in units of the first gap, and poles are at Y_S = −μ_n. At five points Y_12 + Y_13 + Y_23 = κ + Y_45 and images.
The pairing rule is as before: on a pole Y_45 = −μ_h the residues at Y_12 = −μ_a and Y_23 = −μ_d agree where they meet, whenever a + d ≥ h (index rule) or 2p_1·p_3 = μ_a + μ_d − μ_h ≥ 0 (sign rule).

**The known solutions.** For real N let A_n be the integral of ∏|x_ij|^{4p_i·p_j} over n points of R^N, in units where levels have spacing 1. Conformal invariance needs κ = N/2, for every n. N = 2 is the closed bosonic string. N = 1 is the open string summed over all orderings, where only even levels survive.
This is not ours: the four-point function is Virasoro's of 1969, the n-point form is due to Brower and Goddard (1971), and it was studied by Green and Thorn (Nucl. Phys. B367, 462) and Natsuume (hep-th/9302131). Its residues are averages over directions in R^N, which are rational in N, so N can be any real number except 0, −2, −4, ...
Its four-point residue is g_n(Y) = (1−Y)_n (κ−Y)_n / [n! (κ)_n]. It obeys pairing: where 2p_1·p_3 = K is an integer ≥ 0, |x_13|^{2K} is a polynomial, and both residues pick the same term of it.

**Theorem 31.** Assume permutation symmetry, rank ≤ 2n at level n, factorisation, A(φφφ) = 1, 0 < κ ≤ 1 (so −1 ≤ m² < 0), levels 0 = μ_0 < μ_1 = 1 < μ_2 < ..., and five-point pairing by the index rule, or by the sign rule with no gap larger than the first. If φφ exchanges a spin-2 state at the first level, then **μ_n = n for all n**.
So the Coon spectrum, which the index rule allows for open strings, does not exist here.

*Proof.* Write g_1 = 1 + bY(Y − κ − 1), the general quadratic allowed by symmetry and pairing with level 0. Spin 2 means b ≠ 0. Let V(d, w, h, e) be the residue at Y_12 = −1, Y_34 = −μ_w, evaluated at Y_23 = −μ_d, Y_45 = −μ_h, Y_51 = −μ_e. Pairing lets one walk around this pentagon.
1. *Levels 1 and 2.* Pairing with levels 0 and 1 fixes the residue R_11, and R_12 up to one coefficient, with μ_2 free. Pairing (12) with (23), both at level 1, on (45) at level 2 then gives, among other equations, b(μ_2 − 1)(μ_2 − 2) = 0. So μ_2 = 2, and the last coefficient is fixed.
2. *Induction.* Suppose μ_j = j for j < h and the R_{1j}, g_j with j < h are those of the integral, mixed with the constant: residue = t·(integral) + 1 − t, t = bκ. For h ≥ 3 walk (34) → (45) → then (12) → (23) at level d = h−1 → then (45) → (51) at level 0. All three steps are allowed. This gives V(h−1, w, h, 0) = g_w(−(h−1)) for every w < h.
   The difference of the two sides, for the integral, is x(x−1)Q_w with x = μ_h − (h−1). So x = 1 or Q_w = 0.
3. *h = 3.* The same walk ending with (35) in place of (34), at level 1, compares V with g_{h−1}(−x). For h = 3 the difference is x(x−1)(κ+2)(κ+x+2)(κ+x+3)/[2κ²(κ+1)], so x = 1.
4. *h ≥ 4.* Now Q_2 = Q_3 = 0. Their resultant in κ is a product of positive factors and a power of 2x − 1, and at x = ½ the only common root is κ = ½. There the walk of step 3 at level d = h−1 asks for −(2d+1) = 2d+1. So x = 1.
5. *The residues at level h.* R_{1h} is A + Bu² + Cuz + Dz² with u = Y_13 − Y_23, z = Y_14 − Y_51 − Y_24 + Y_25 and coefficients polynomial in v = Y_34 − Y_35. Its values at Y_34 = −w, w < h, are known. If the numbers v_w² are distinct they fix C and D, and fix A and B up to multiples of ∏(v² − v_w²). The walk to g_{h−1} at Y_23 = −(h−1), Y_51 = 0 ties the two multiples together, and
   the symmetry of the pentagon at Y_34 = Y_45 = −h removes the last one. Then g_h follows. The v_w² are distinct unless κ is an integer. For κ = 1 only R_12 and R_13 are needed, and the exact solve at levels ≤ 4 fixes them. ∎

**What is left free.** At five points, at integer levels and κ = 1, 1/2, 2/7, the solutions form a two-dimensional space: the integral and the constant. So five points fix the spacing but not the mass, exactly as for open strings.

**Theorem 32 (known in substance, Green and Thorn 1991).** For the integral over R^N, positive norms leave only N = 1 and N = 2, that is m² = −½ or m² = −1, for D ≥ 3. For N = 1 also D ≤ 26.

*Proof.* The level-1 four-point residue has leading term Y²/κ, so κ > 0. If N > 2, that spin-2 state has mass² 1 − κ < 0, a tachyon with spin. Let 0 < N < 2 and M² = 1 − N/2 > 0. Take three legs at total level 1, with p_1 and p_2 joined at level 1, and α = 2p_1·p_3. The residue of A_6 is

    2(1 − 2/N) V·V' + (8/N) T:T',   V = Σ p_i ⟨x_i²⟩,  T = Σ p_i p_j ⟨x_i·x_j⟩,   and P^μ T_{μν} = −(M²/2) V_ν.

In the rest frame the spin-1 parts cancel and the spin-0 part is (8/N)[(tr T)²/(D−1) − (T_00)²], where tr is over space. Here T_00 = −(α+1)(N+2α−2)/8 vanishes at α = −1 and tr T = 2(N−1)/N there. For N ≠ 1 the two are therefore independent functions of α, and some combination of states has tr T = 0, T_00 ≠ 0: a negative norm, in every D. For N = 1, tr T = 5T_00 and the norm is
∝ 25/(D−1) − 1, so D ≤ 26. ∎

Both cases occur for D ≤ 26: they are the closed string, and the open string summed over orderings. That D ≤ 26 is needed at N = 2 is classical and was not rederived. We have not seen the full text of Green and Thorn; arXiv:2406.10176 reports that they found ghosts at the first excited level of the six-point function unless N = 1, 2.

**What does not work: the closed version of Theorem 26.** Theorem 31 fixes the levels and Theorem 32 the mass, but only inside the family of the integral. We tried to derive that family from pairing at six points, as for open strings. An exploratory solve with both kinds of loci, levels ≤ 2 and total level ≤ 6, leaves 28 independent solutions on the residues of total level ≤ 3, not two.
Most of them sit on the diagram with three pairs. That solver has not been validated against a known six-point amplitude and is not kept in the project, so the number is indicative only. "Pairing plus unitarity gives the closed string" is open, and external gravitons were not studied: the graviton appears here only as the massless spin-2 state exchanged at κ = 1.

**What is new and what is not.** A linear closed-string spectrum was already derived at four points from high-energy softness and level truncation (arXiv:2408.03362). New, as far as we found, is the route from five-point pairing and permutation symmetry, and that it excludes the Coon spectrum. The search was not exhaustive.

**Checks (`closed.py`).** The full five-point equations modulo a prime for κ = 1, 1/2, 2/7 and both rules: integer levels ≤ 4 give two solutions; nine other lists, three Coon ones and several with large gaps included, give only the constant. So the gap condition may not be needed. Steps 1, 3 and 4 and the algebra of Theorem 32 are symbolic. Steps 2 and 5 are by hand. Nothing here is in Lean or independently reviewed.

### Gluons with maximal supersymmetry

Here the external states are massless and pairing is derived, not assumed.

**Setting.** Colour-ordered trees of the 4D N = 4 vector multiplet, s_ij = 2p_i·p_j, chords X_ij as before (m² = 0). Supersymmetry makes the four-point amplitude A^SYM · M_4(X_13, X_24) and the five-point MHV amplitude A^SYM · (M_e + E M_o),
with M_e, M_o functions of the five chords and 2E the parity-odd trace: ⟨12⟩[24]⟨43⟩[31] = T + E, T = (s_12 s_34 − s_14 s_23 + s_13 s_24)/2, E² = T² − s_12 s_24 s_34 s_13. The split is unique, since E changes sign under parity and the chords do not. Neither function has a pole at E = 0, where the momenta span three dimensions and parity acts trivially. (The conjugate amplitude is not used.)

**Hypotheses (G).**
- G1. The other orderings are the same functions with relabelled momenta; cyclic and reflection symmetry.
- G2. M_4, M_e, M_o are meromorphic with simple poles only at planar X = −k, k = 1, 2, ..., and never at two crossing chords at once. Massless poles are those of A^SYM, with M_5 → M_4 and M_4 → 1 on them. So there is no tachyon.
- G3. Disk monodromy relations with phases e^{iπ s_ij}, the unit of s being the level spacing.
- G4. A residue at level a has degree ≤ a in the chords crossing its chord for M_4 and M_e, and ≤ a − 1 for M_o (E counts as degree 1), jointly for two compatible chords. The superstring obeys this. It is an assumption on degrees, not only on spin: it follows from "spin ≤ level + 1" if one also assumes that massive poles factorise on massive N = 4 multiplets, whose lowest component then has spin ≤ level − 1.

**Theorem 33.** Under (G) every residue of M_4, and every maximal residue of M_e and M_o, at all levels, is that of the open superstring.

*Proof.*
1. *Pairing.* On a pole s_45 = −h, moving leg 1 gives A(12345) + e^{iπs_12}A(21345) + e^{iπ(s_12+s_13)}A(23145) = 0 and the relation with conjugate phases, since the fourth ordering has no such pole. Hence A(12345) = −A(21345) sin(πs_13)/sin(π(s_12+s_13)).
   A(21345) has poles in s_13 only at 0, −1, −2, .... So A(12345) vanishes at s_13 = K = 1, 2, ..., at generic values of the other invariants. Take X_13 = −a + u, X_24 = −d − u, on which K = a + d − h is fixed. The 1/u term of A(12345) must vanish, so the two residues at u = 0 are equal, for M_e and M_o separately because both signs of E occur.
   At K = 0 the only pole of A(21345) is the gluon's, 1/⟨13⟩. It is absent on [13] = 0, where E = −T. So there ΔR_e = T ΔR_o, Δ being the difference of the two residues.
   *Second rule.* Move leg 2 instead, on no pole: A(12345) = −e^{±iπs_23}[A(13245) + e^{±iπs_24}A(13425) + e^{±iπ(s_24+s_25)}A(13452)]. At s_24 = K_1, s_25 = K_2, both positive integers, the bracket is the same for both signs and finite, so it is 0, and A(12345) = 0. Where the poles X_13 = −a and X_24 = −d meet, K_1 + K_2 = a + d.
   So the two residues are also equal there, for every h. At K_1 = 0 the same holds on [24] = 0, where E = −T, and gives ΔR_e = T ΔR_o. At K_2 = 0 it holds on [25] = 0 and gives ΔR_e = T' ΔR_o, T' = (s_12 s_45 − s_15 s_24)/2.
2. *Massless edge.* The gluon pole at X_24 = 0 is 1/⟨23⟩. On ⟨23⟩ = 0, E = (s_13s_24 − s_12s_34)/2 and M_e + E M_o = M_4(X_14, X_25), which has no pole in X_13. So R_e + E R_o = 0 at X_24 = 0. By reflection the same holds at X_35 = 0 with E = (s_14s_23 − s_13s_24)/2.
3. *Odd part.* Put Y = X + 1. Then M_o has poles at Y = 0, −1, −2, ..., the degree is at most the Y-level, and in terms of Y the integers K, K_1, K_2 become K − 1, K_1 − 1, K_2 − 1, all ≥ 0. So the two rules of step 1 are exactly the two pairing conditions of arXiv:2610.01101 (its rectangles Q_+ and Q_−), whose classification (Eq. S34 at n = 5) gives R_o = t R^KN(X + 1) + q.
   For the string R_o = −R^KN(X + 1): M_o is minus the Koba-Nielsen integral with every chord shifted by one.
4. *Even part.* Two solutions with the same R_o differ by δ of degree ≤ level, which pairs for all K ≥ 0 and all K_1, K_2 ≥ 0 and vanishes when a crossing chord is 0. Set δ = 0 whenever a level is 0. Then δ obeys the full set of conditions of the same classification, so δ = t' R^KN + q', and δ = 0 at level 0 gives t' = q' = 0. So R_o fixes R_e.
5. *q = 0.* Subtract the string solution times −t. What is left has R_o = q at all levels. Take a = 2, h = 1 at X_24 = X_35 = 0, where s_13 = 1 and s_23 = s_34 = 0. Step 2 at X_24 = 0 gives R_e = −q s_24/2, and at X_35 = 0 it gives R_e = +q s_24/2. So q = 0.
6. *Normalisation.* At four points the same monodromy argument makes g = M_4 Γ(1+X+Y)/[Γ(1+X)Γ(1+Y)] entire. Its value g(−a, Y) is a constant times Res_{X=−a} M_4 / [Y(Y−1)...(Y−a+1)]. The numerator has degree ≤ a by G4 and g is entire, so g(−a, Y) does not depend on Y. Since g(X, 0) = 1, it is 1, and the residues of M_4 are the string's.
   At five points let R_e, R_o be −t times the string's, and take a > h ≥ 1. Near X_13 = −a + x, X_24 = y, on ⟨23⟩ = 0 at y = 0, the residue of M_e + E M_o at X_14 = −h is R(y)/x + f(x, y) with R = R_e + E R_o and f regular. At y = 0 it equals the M_4 residue R_h(X_25), so R(0) = 0 and f(x, 0) = R_h(X_25).
   At y = −x, s_13 = a − h ≥ 1 and it vanishes by step 1. Letting x → 0, R'(0) = R_h(X_25). This is linear in R, R_h is not zero, and the string obeys the same relation with the same R_h. So −t = 1. ∎

**What each input does.**
- *Monodromy is needed.* Add c ∏X_ij · A^KN(X + 2) to M_e, the product running over the five chords. The sum obeys G1, G2 and G4: the added term has no massless pole, vanishes when a chord is 0, has poles at X = −2, −3, ... and degree ≤ a. M_4 does not change.
  So supersymmetry, the integer spectrum, G4 and the full four-point amplitude do not fix the five-gluon amplitude. Whether that term can be extended to six points with positive norms was not studied.
- *Residues only, not the amplitude.* Multiply every ordering of A_5 by 1 + c ∏_{i<j} sin πs_ij. The factor is entire, symmetric in all legs and equal to 1 on every pole. So the result obeys G1 to G4 with the same M_4 and the same residues, and differs by a five-gluon contact term. Theorem 33 therefore does not exclude contact deformations such as those of arXiv:2610.10712. It says that those obeying G1 to G4 leave the maximal residues alone. Fixing the amplitude needs a growth condition, as in Theorem 34.
- *The degree bound is needed.* With the even degree raised by one, three solutions survive at levels ≤ 3.
- *Pairing gets a reason here.* In Theorem 26 it is an assumption, and Theorem 25 needed an auxiliary crossed function. Here that function is the physical amplitude in another ordering, and pairing is monodromy plus "no tachyon". Monodromy itself is assumed.

**Limits.** Five points and 4D N = 4 only. Supersymmetry supplies the polarisation structure, so this is not "gauge invariance forces the string". Unitarity is not used, so D ≤ 10 does not come out. Maximal residues are fixed, not terms without them. The external gluons come with the whole multiplet, and only MHV and its conjugate occur at five points; Theorem 34 treats every n, with a Regge bound in place of G4.

**What is new and what is not.** The five-gluon superstring amplitude, monodromy and the classification used in steps 3 and 4 are known (arXiv:2610.01101 for the last). Uniqueness of the four-point amplitude with maximal supersymmetry is known by other routes (arXiv:2609.29919, arXiv:2610.02124), and arXiv:2612.00152 derives the n-point scalar disk integral from zeros, complete monotonicity and maximal softness.
**The main statement was largely known.** Boels and Hansen (arXiv:1402.6356, section 5.1) fixed all maximal five-gluon residues in 2014, in any D, from monodromy, the integer spectrum, no tachyon and a bound on the growth of residues. They assume that the residues are combinations of the two Yang-Mills amplitudes. We missed this paper at first.
New, as far as we found: that assumption is replaced by 4D N = 4 supersymmetry; the pairing rules are derived from monodromy for an unknown amplitude; and the shift by one turns the odd part into the scalar problem. For the string itself that shift is a known identity. The search was not exhaustive.

**Checks (`gluon5.py`).** Signs of E from spinors at random points. The superstring's residues obey every rule at levels ≤ 5. The rules alone leave one solution at levels ≤ 2, 3, 4, and it is the superstring; without pairing 52 are left at levels ≤ 3. The solve is modulo a prime, which can only enlarge the space; it uses only the first rule of step 1 and is a check, not part of the proof. The referee repeated it over the rationals at levels ≤ 3. Not in Lean. Refereed; see section 6.

### Any number of gluons

**Setting.** Colour-ordered trees A_n(ordering) of the massless vector multiplet with 16 supercharges (4D N = 4, or 10D N = 1), s_I = (Σ_I p)², s_ij = 2p_i·p_j. F is the (n−3)! × (n−3)! matrix of disk integrals (rows: orderings; columns: Yang-Mills amplitudes), so the superstring is A = F A^SYM.

**Hypotheses (M).**
- M1. Disk monodromy relations with phases e^{iπ s_ij}, for every n.
- M2. A_n(ordering) is meromorphic with simple poles only in its planar s_I, none at s_I > 0: no tachyon. Massless poles factorise on the vector multiplet (in 4D on each of the branches ⟨ij⟩ = 0 and [ij] = 0), and A_3 is that of SYM.
- M3. Supersymmetry.
- M4. *Growth.* Boost two adjacent legs 1, 2 together, fixing P = p_1 + p_2, so that s_2j = z c_j + O(1) and s_1j = −z c_j + O(1) for 3 ≤ j ≤ n−1, with all c_j > 0; their states turn with them. For A_n(1, 2, σ, n): it is O(z^{β − s_12}) with some β < 2 as z → +∞; it is bounded by a power of |z| in a half-plane Re z ≥ a > 0; and it has finite order in the strip |Re z| ≤ a for large |Im z|. For A_n(2, 1, σ, n) the same with z → −z, because there s_1j is the planar invariant: z → −∞ and Re z ≤ −a. (At z > 0 the string has poles in that ordering.) This is asked for momenta in the open region of step 4 and every boost plane there, so for both null directions. For n ≥ 5 that region has no points with real Lorentzian momenta: three of the legs 3, ..., n would need pairwise opposite signs of the energy. So M4 is a condition on the continued amplitude. The superstring obeys all three clauses, by step 4 applied to F and Lemma A, with β = 1, the intercept of the gluon trajectory. A bound for real momenta only is not enough (see Consequences).

Massive levels, their spacing, pairing, a spin bound level by level, and factorisation on massive poles are not assumed.

**Facts quoted from the literature.**
- L1. F has poles only at planar s_I = −1, −2, .... In a basis (a, ρ, b, c) with a, b, c fixed, det F is the product of Γ(1 + s_I)^{m_I} over channels I (I and its complement counted once) planar in some ordering of the basis, up to a sign (+1 when rows and columns are ordered alike) and divided by the product of Γ(1 − s_I)^{m_I} over I = {c} ∪ S, S a non-empty subset of the legs in ρ, with m_I = (|I|−2)!(n−|I|−2)! (checked at n = 5, 6).
- L2. The tree amplitudes of the open superstring in the pure-spinor formalism are F A^SYM for the whole multiplet (arXiv:1106.2645). They factorise correctly on massless poles and obey monodromy. (That this formalism agrees with RNS is proved for up to four fermions. The theorem does not need it: "the open superstring" means F A^SYM.) The monodromy relations have (n−3)! independent solutions at generic kinematics.
- L3. SYM obeys the KK and BCJ relations. Disk integrals with exponents shifted by integers are related by rational matrices acting on the forms, i.e. on the columns of F.

**Lemma A (growth of SYM and of the string).** Under the boost of M4, A_n^SYM(1, 2, σ, n) = O(z) for every n, in 4D and 10D and for all external states; for one boson and one fermion in the pair it is O(z^{1/2}). In the region of step 4, A_n^string is z^{−s_12} times the same power.

*Proof.* For SYM this is power counting along the hard line in light-cone gauge, the method of arXiv:0801.2385. Work with 10D fields; 4D N = 4 is the case of momenta in four dimensions. The boosted momenta are p_2 = z a q + O(1) and p_1 = P − p_2, with q null, fixed and q·P = 0.
- *Set-up.* Legs 3, ..., n make a background that solves the field equations and does not depend on z. Legs 1 and 2 are the two ends of a line of fluctuations in it. For a proper block w of consecutive legs of 3, ..., n, q·p_w ≠ 0 at generic points, so its field can be put in the gauge q·A_w = 0. In the region of step 4 this holds everywhere, since q·p_w is ± a sum of c_j's. Only the full block has q·P = 0; it attaches to 1 and 2 in a single vertex V.
- *One gauge for everything.* Use the gauge q̃·A = 0 with q̃ null, q̃·P ≠ 0, and let q̃ → q at fixed z. The only term that could diverge is the 1/(q̃·P) part of the full block's propagator. It is proportional to P·V or to P·J, J the current of legs 3, ..., n. Both vanish exactly: P·V = 0 because legs 1, 2 are on shell and transverse, P·J = 0 because the current is conserved. So in the limit the full block is A = J/P², with J computed in the gauge q·A_w = 0. If the full block is a fermion it is Ψ = P̸χ/P², with no gauge pole.
- *Hard line.* Take the gauge q·a = 0. The line carries k = z a q + O(1) with k² = O(z) and q·k = O(1). So the gluon propagator is a term q_μ q_ν of order 1 plus O(1/z), and the fermion propagator is a term q̸ of order 1 plus O(1/z). A boosted polarisation in this gauge is O(z) q + O(1): q·p_i and q·ε_i are both O(1/z), so their ratio in the gauge shift is O(1). A boosted spinor is z^{1/2} ξ + O(z^{−1/2}) with q̸ξ = 0.
- *Vertices.* All are O(1), because the terms with z come as q·A or q·a, and q contracted with the gluon propagator is zero. A vertex vanishes if both its hard ends are of type q (q_μ, q̸ or ξ): q² = 0, q·A = 0, q̸A̸q̸ = 0 (which covers ξ, since q̸ξ = 0 means ξ = q̸η), and q̸q̸ = 0 when a background fermion turns a gluon into a fermion. The four-gluon vertex vanishes in the same way.
- *Count.* With m vertices there are m − 1 propagators and at most m ends of type q. An external end of type q gives z (gluon) or z^{1/2} (fermion). A propagator gives 1 if both its ends are of type q and at most 1/z otherwise. If e external ends are of type q, at most (m − e)/2 propagators are free of 1/z. For two gluons the power is then at most e − (m − 1) + (m − e)/2 = 1 + (e − m)/2, which is ≤ 1 for m ≥ 2; for m = 1, e ≤ 1 gives 1. The same count gives at most 1/2 for a boson and a fermion, and at most 0 for two fermions.
- *The full block.* For two gluons, a_1·a_2 = O(1) multiplies (p_1 − p_2)·A = O(z), and the other two terms are O(z) because P·a_i = O(1). For two fermions, ξA̸ξ' gives O(z). For a boson and a fermion, z q̸ξ = 0 leaves O(z^{1/2}).

Most of this is known in the language of BCFW shifts: gluons in any D (arXiv:0801.2385), gluons with matter around them (arXiv:0808.0504), and all pairs including fermions in any even D (arXiv:1008.3101, Appendix A, Table 2; the case of two fermions is only sketched there). The change from shifts to boosts is in arXiv:1305.7442, for four gluons in 4D. The string follows from A = F A^SYM and the limit of F in step 4, which does not use this lemma. ∎

**Lemma B (poles).** In any D ≥ 4 and for n ≥ 5 let I ≠ J be two channels, also up to complement. On no component of {s_I = const} (for a pair, either branch ⟨ij⟩ = 0 or [ij] = 0 when the constant is 0) is s_J constant.

*Proof.* J separates two legs a, b that lie on the same side of I; otherwise J would be I or its complement. Say a ∈ J. Rotate p_a, p_b with p_a + p_b fixed. This is a connected group, so it preserves components, and it does not change s_I. It changes s_J unless K = P_J − p_a is parallel to p_a + p_b, or s_ab = 0 on the whole component.
- *K parallel.* If K or P_{J^c} − p_b is a single null momentum, for s_ab ≠ 0 it would have to vanish, which has codimension at least 2. Otherwise both are sums of at least two momenta, and it is a condition of codimension 3.
- *s_ab = 0 on the component.* If I or its complement is {a, b}, use a pair on the other side of I; there is one, because J is not a single leg. If not, the side of I that contains a, b has a third leg c. Apply the first case to J' = {a, b} with the pairs (a, c) and (b, c): s_ab can stay 0 only if also s_ac = s_bc = 0 on the component. But s_ab = s_ac = s_bc = 0 has codimension at least 2 for n ≥ 5 (at n = 4 it has codimension 1 in 4D). ∎

**Theorem 34.** Under (M), A_n is the open superstring's tree amplitude for every n.

*Proof.* Induction on n. Assume the claim below n (n = 3 is M2).
1. *Dividing by F.* For a basis of orderings (a, ρ, b, c) put B = F^{-1}A. Both A and the string obey monodromy, whose solution space has the dimension of the basis. So a change of basis acts on A and on the rows of F by the same matrix, and B for different bases is related by the field-theory BCJ matrices, which are singular only where some s_J = 0.
2. *B has no massive poles.* Let s_I = x ≠ 0 at a generic point. By Lemma B no other channel is constant there (n ≥ 5; at n = 4 it is clear).
   - If x is not a positive integer, choose c ∈ I and a, b ∉ I. Then I = {c} ∪ S is not planar in any ordering of the basis, so A and F have no pole there. By L1 det F is finite and not 0. So B is regular.
   - If x = 1, 2, ..., choose b ∈ I and a, c ∉ I. By "no tachyon" A has no pole, F has none, and by L1 det F is finite and not 0. So B is regular.

   The choices are possible because 2 ≤ |I| ≤ n − 2, and by step 1 the result holds in every basis. So A = F B has massive poles only where F has: **massive poles lie only at the negative integers**.
3. *Massless poles.* At s_I = 0 the lower amplitudes are the string's by induction, so Res A = Res A^string = F Res A^SYM. In 4D this holds on each of the branches ⟨ij⟩ = 0 and [ij] = 0. F is finite and invertible there (L1), so Res B = Res A^SYM. B obeys the field-theory KK and BCJ relations, and supersymmetry because F depends on the s_ij only. Hence Δ = B − A^SYM is supersymmetric, obeys BCJ and has no poles.
   What is left is a set of codimension two, by Lemma B. For P² ≠ 0 the space of kinematics is smooth along the boost orbit, so Δ is holomorphic there (Hartogs). At n = 4 use A_4 = f(s, t) A_4^SYM instead: g = f/F has no poles and equals 1 at s = 0 and at t = 0, so (g − 1)/(st) is entire, and st A_4^SYM has no poles.
4. *Growth.* Take the (n−3)! orderings (1, 2, σ, n) for rows and columns, in the region c_j > 0 for both null directions, s_ij > 0 for 3 ≤ i < j ≤ n. It contains an open set of real momenta for every n and D ≥ 4: take the metric E² − x² + y² − (rest)², p_3, ..., p_{n−1} null with E > 0, x > 0 and y small, p_n null with E > 0 and the opposite sum of the other components, and the boost in the (x, y) plane. There all integrals converge.
   - *Limit of F.* In the frame z_1 = ∞, z_n = 0, z_2 = 1/t the z-dependence is ∏(1 − t x_j)^{s_2j}, which with t = τ/|z| tends to exp(−(z/|z|) τ Σc_j x_j) and is bounded by a decaying exponential in τ. By dominated convergence z^{s_12} F → M for |arg z| < π/2.
   - *M is invertible.* In det F the factors that depend on z are Γ(1 + s_{2T})/Γ(1 − s_{1T}) to the power m_T, T running over the non-empty subsets of {3, ..., n−1}. Here s_{2T}, s_{1T} are the invariants of T with leg 2 or 1, and m_T = (|T|−1)!(n−3−|T|)!. By Stirling each pair gives (z c_T)^{κ_T}, c_T = Σ_T c_j, with κ_T = −Σ s_ij over i in T, j in {3, ..., n} outside T. The powers of z add up to −(n−3)! s_12, so
     det M = ∏_T c_T^{m_T κ_T} · ∏_{|T|>1} Γ(1+s_T)^{(|T|−2)!(n−|T|−2)!} · ∏_T Γ(1+s_{T∪n})^{(|T|−1)!(n−|T|−3)!} ≠ 0.
   - *Right half-plane.* For Re z ≥ a_1 with a_1 large, F is bounded and 1/det F is bounded by a power (Stirling), so by M4 Δ(1, 2, σ, n) has a power bound for Re z ≥ max(a, a_1). On the ray z → +∞ it is O(z^{max(β,1)}), by Lemma A.
   - *Left half-plane.* The same holds for Δ(2, 1, σ, n) with z → −z, i.e. for Re z ≤ −max(a, a_1) and on the ray z → −∞. Field-theory BCJ carries it to Δ(1, 2, σ, n); its coefficients are rational in z with poles in a bounded region.
   - *The strip between.* Take an integer K and shift s_2j → s_2j + K, s_1j → s_1j − K for 3 ≤ j ≤ n−1, s_2n → s_2n − (n−3)K, s_1n → s_1n + (n−3)K. This respects momentum conservation and multiplies the integrand by a polynomial that is bounded on the domain. For given Y > 0 and K large the shifted F' is bounded on the half-strips |Re z| ≤ max(a, a_1), |Im z| ≥ Y, and det F' has no zeros there (near z = 0 this fails, because of the terms d_j/z): its z-independent factors are Γ(1 + s_I) with s_I > 0, and the others have arguments with positive real part.
     By L3, F = F' R with R a rational matrix on the right. R = F'^{-1}F is finite at a point of the half-strip, so it is a rational function of z with finitely many poles. They lie where F has poles (s_{2T} = −k) or det F' has zeros (s_{1T} a positive integer). With s_{2T} = c_T z + b + d_T/z and c_T, d_T > 0, b real, the roots are real or have |z|² = d_T/c_T, and the same holds for s_{1T}. So for |Im z| ≥ Y, Y large, R and hence F is bounded by a power. There Stirling also bounds 1/det F by a power, because the arguments of the Γ's stay away from the negative axis. So F^{-1} is bounded by a power.
     This also covers the strip between a and a_1, where M4 bounds A by a power. On the other side, −max(a, a_1) ≤ Re z ≤ −a, use the ordering (2, 1, σ, n) and its F in the same way. So Δ has a power bound on the edges of the two half-strips |Re z| ≤ a, ±Im z ≥ Y, and finite order inside them. Phragmén-Lindelöf in each half-strip gives a power bound.
   - *Result.* z → 0 is the same with the two null directions exchanged. So Δ is a Laurent polynomial in z (in z^{1/2} for one boson and one fermion) with all powers strictly between −2 and 2. This holds for an open set of boost planes, hence for all. So for p_3, ..., p_n in an open set, **legs 1 and 2 enter Δ with total spin below 2 only** (in 10D: with first Spin(9) weight λ_1 < 2).
5. *Supersymmetry.* Fix P with P² ≠ 0. The 16 × 16 states of the pair at fixed momenta are one copy of the 2⁸-dimensional module C of the 16 supercharges. Over all directions the pair space is the sum over l ≥ 0 of C ⊗ V_l, V_l of spin l ((l,0,0,0) of Spin(9) in 10D). These summands are irreducible under supercharges and rotations together, and no two are equivalent. In 4D C contains spin 2, so C ⊗ V_l contains spin l + 2. In 10D C = 44 + 84 + 128 with 44 = (2,0,0,0), so C ⊗ V_l contains (l+2,0,0,0).
   Let X be the irreducible component of the space of (p_3, ..., p_n) with sum −P that contains the open set of step 4. X is preserved by rotations, since they form a connected group. Let N be the set of pair states ψ with Δ(1, 2, σ, n)(ψ; p_3, ..., p_n; states) = 0 at all points of X and for **all** states of legs 3, ..., n.
   - The part of Δ in a given C ⊗ V_l is an integral over the compact group Spin(D−1) of rotations of the pair about P. For P² ≠ 0 and generic p_3, ..., p_n the orbit stays at smooth points, so this part is holomorphic on the smooth part of X. By step 4 its components with spin (λ_1) ≥ 2 vanish on an open set of real points, so they vanish on X. So N contains every pair state with spin (λ_1) ≥ 2.
   - N is stable under rotations. It is stable under supercharges, because moving a supercharge from the pair to the other legs only changes their states.

   So N contains each summand completely or not at all, and it meets every one. (The sum is effectively finite: for l ≥ 4 every state has spin ≥ 2 already.) P was any vector with P² ≠ 0. Hence Δ = 0 on the orderings (1, 2, σ, n) on an open set, so everywhere. They are a BCJ basis, so B = A^SYM. ∎

**Consequences.**
- *The freedom of arXiv:2610.10712 is gone.* Its families obey monodromy and massless factorisation for all n. By Theorem 34 they fail M2 or M4: their B is not SYM, so once resummed it has massive poles outside the allowed set, or is not meromorphic, or grows too fast.
- *The bosonic string* obeys M1 with a tachyon. Then step 2 lets B keep a pole at s_I = 1, as in the known (DF)² + YM form (arXiv:1803.05452).
- *Without supersymmetry* the result still holds for gluons: Theorem 35.
- *Growth at complex z matters.* Take A_4 = A_4^string (1 + c sin πs sin πt sin πu). The factor is symmetric in s, t, u, so monodromy and supersymmetry survive. It is entire and equals 1 at every integer s or t, so poles and residues do not change. For real z it is bounded, but it grows exponentially at complex z, which M4 forbids. So at four points M1 to M3 plus real Regge behaviour do not suffice. At five points ∏ sin πs_ij does the same. A family for all n was not constructed.

**Limits.** Monodromy is a strong, stringy input: it encodes a disk worldsheet, and it is assumed at all n with the same α'. So this says which amplitudes are compatible with monodromy; it does not derive strings from field-theory principles. (Theorem 39 weakens this input.) Positivity is not used, and D ≤ 10 is not derived: D = 4 or 10 is built into the multiplet. M4 is assumed for every external state. It is also strong: it fixes the Regge slope to that of M1, bounds the intercept, and controls complex z in kinematics that no real scattering reaches.

**What is new and what is not.** Known: monodromy relations, the matrix F and its factorisation, and the twisted period relations. The form F B with B obeying BCJ is known for the open bosonic string (arXiv:1602.01674, checked to n = 7), not for a general amplitude. The determinants of L1 and step 4 are cases of known theorems on hypergeometric period matrices (Douai and Terao 1997; alg-geom/9709017, Theorem 6.2; arXiv:2412.06705). The massless case of Lemma B is in arXiv:1812.06454. Boels and Hansen (arXiv:1402.6356, section 5.2) sketched a bootstrap of n-gluon amplitudes from monodromy, assuming the integer spectrum and a Yang-Mills basis. arXiv:2612.00152 and arXiv:2610.01101 reach the scalar disk integrals for all n from other axioms.
New, as far as we found: that "no tachyon" removes every massive pole of that factor, that the integer spectrum comes out, and that supersymmetry with intercept < 2 then forces SYM for all n. The search was not exhaustive.

**Checks (`allgluon.py`).** An independent look at steps 1 and 2: the number of residue vectors monodromy allows, at random kinematics for all channels at n = 4, 5, 6 (s_I = −3, −2, −1, 1, and none at −0.4), and at n = 7 for s_I = −1, −2; at n = 6 also for four-dimensional momenta. The twisted period relation, another form of L1, at n = 5. Step 4: at n = 5, det(z^{s_12} F) tends to the formula for det M at three kinematic points with |z| = 10³ to 10⁵ and arg z = 0, ±1, 1.3. In `attack34/`: det F at n = 5, 6, det M at n = 4, 5, 6, Lemma A (MHV to n = 7, NMHV at n = 6, 10D gluons to n = 8), Lemma B at n = 5, 6, 7, and the boost weight of supersymmetric contact terms, F⁴ having the smallest (2; F⁴ violates BCJ, and the first contact term at four points that obeys it has weight 3). Everything else is by hand. The attack also tested one candidate at n = 5, the ζ_3 term of F times A^SYM: it has weight 3 in every adjacent pair, so M4 excludes it. The referee's separate code measured the powers of Lemma A in 10D SYM with up to six fermions, to n = 7, and in 4D (`../independent/review34/check_lemmaA.py`). Not in Lean. Refereed; see section 6.

### Gluons without supersymmetry

**Hypotheses (N).** Colour-ordered n-gluon trees in D dimensions, 4 ≤ D ≤ 10, gauge invariant, with M1 (monodromy), M4 (growth, for all polarisations and every adjacent pair) and
- N2. As M2, with massless poles that factorise on the gluon only, and A_3 the Yang-Mills vertex. (So the absence of an F³ vertex is an input. An extra clause for D = 4 in earlier versions is not needed when five gluons are included, see the proof.)

No supersymmetry, fermions, scalars or massive spectrum are assumed.

**Lemma C.** Let Δ obey the field-theory KK and BCJ relations, and let it be O(z^β) under the boost of legs 1, 2 in every ordering where they are adjacent. Then it is O(z^{β−1}) in every ordering where they are not.

*Proof.* Let m(α|ρ) be the tree amplitudes of the bi-adjoint scalar. In α they obey the same relations as Δ, and their columns span all solutions. So Δ(α) = Σ C(α, ρ) Δ(1, 2, ρ, n) with C = m(α|·) m(·|·)^{-1}, both factors on the basis (1, 2, ρ, n).
In m(1, 2, σ, n | 1, 2, ρ, n) the diagrams with a pole 1/s_12 stay finite as z → ∞. Together they are m/s_12 for n − 1 legs, one of them massive, a matrix of full rank (n−3)!. So the inverse is O(1). If 1 and 2 are not adjacent in α, no diagram has the pole 1/s_12. Every diagram then has a propagator between 1 and 2, which is O(1/z). So C = O(1/z). ∎

**Theorem 35.** Under (N), A_n is the gluon tree amplitude of the open superstring for every n, and the massive levels are the integers.

*Proof.* Steps 1 to 4 of Theorem 34 do not use supersymmetry for n ≥ 5 (in step 3 the string's gluon trees also have only gluons on massless poles; Lemma B holds in any D). For n = 4 step 3 used it. Instead: step 4 keeps s_12 ≠ 0, and there t = 0 and u = 0 do not meet, since s + t + u = 0. The residues at each match those of Yang-Mills, so Δ is holomorphic along the boost. The steps give B = F^{-1}A = A^YM + Δ, with Δ gauge invariant, holomorphic, obeying KK and BCJ, and containing powers of z strictly between −2 and 2, so between −1 and 1, for every adjacent pair.
By Lemma C the powers for a non-adjacent pair are below 1 in size, so only z⁰ occurs: **Δ(1, 2, ..., n) does not change when two non-adjacent legs are rotated together, momenta and polarisations, with their total momentum fixed.** This is far too rigid:
- *n ≥ 5, D ≥ 5.* Leg 1 is not adjacent to 3 or 4. The rotations that fix k_1 and k_3 form SO(D−2), acting on the transverse polarisations of both. Its only invariant pairing for D − 2 ≥ 3 is the scalar product, so Δ = ⟨ε_1, R ε_3⟩ g, with g independent of ε_1 and ε_3. In the same way Δ = ⟨ε_1, R' ε_4⟩ g'. As functions of ε_1 these are proportional only if Rε_3 ∥ R'ε_4, which fails for generic ε_3, ε_4. So Δ = 0.
- *n ≥ 5, D = 4.* Combine rotations of the pairs (1, 3) and (1, 4). They fix the total K of legs 1, 3, 4, with K² ≠ 0 generic. The orbits on the spinors of the three legs have the full dimension 12 − 4 = 8 (`allgluon.py`), so they contain the little-group scaling of leg 1 alone. Δ does not change along the orbit, but this scaling multiplies it by a^{∓2}. So Δ = 0.
- *n = 4.* BCJ says that Y = Δ(1, 2, 3, 4)/s_13 is symmetric in all legs. s_13 is fixed by rotations of (1, 3), so Y is invariant under these, and by symmetry under rotations of every pair. For D ≥ 5 the first argument gives Y = 0.
  For D = 4 two opposite helicities have spin ≥ 2, so all helicities are equal. Then Y = c [12][34]/(⟨12⟩⟨34⟩) with c constant. Δ = s_13 Y is the equal-helicity amplitude of one F³ vertex. It is finite on the ordinary branches of s_12 = 0, where ⟨12⟩ and [34] vanish together, but blows up where all λ are parallel. At four points alone it passes every condition (`../independent/attack58/check_f3_n4.py`). *Five gluons remove it* ([attack100](../independent/attack100/report.md), rechecked). Take B_5(−++++), with B = F^{-1}A. The Yang-Mills part is zero. Δ_4 vanishes unless all helicities are equal, so by factorisation the only poles are at [12] = 0 and [15] = 0. So [12][15]B_5 has no pole in codimension one. The variety of five-point spinors is normal (a complete intersection, singular in codimension 5), so this function is regular. At [12] = 0 it equals [15] Δ_4(P, 3, 4, 5) times a finite three-point factor. That grows like 1/ε where λ_3, λ_4, λ_5, λ_P become parallel, while [15] stays finite. (Other orderings have poles at s_13 = 0 and s_14 = 0. F^{-1} does not carry them into B(12345): the entry of F that mixes the orderings contains a factor s_13.) So c = 0, and the mirror image removes the all-minus case.

So Δ = 0 and A = F A^YM. ∎

**The cubic vertex at four points, D = 4.** Suppose N2 is weakened at four points: massless scalars or vectors with any cubic couplings to two gluons may be exchanged, with positive norms. BCJ and growth still fix A_4(−−++) of B: write it as ⟨12⟩²[34]² y/(s_12 s_23). BCJ makes y symmetric under s_23 ↔ s_13. In the pair (2, 3) the prefactor alone grows like z², so M4 forces y to be constant in s_12 at fixed s_23, hence constant.
A scalar coupled to F² would give the residue at s_12 = 0 a term |c_0|², and an F³ vertex a term |c_1|² s_23, next to the Yang-Mills term 1/s_23. So both couplings vanish: at four points the **Yang-Mills vertex is an output**. For n ≥ 5 we still assume that only gluons are exchanged at massless poles.

**What this means.** Supersymmetry is not an input for the gluon amplitudes. The superstring is selected against the bosonic string by "no tachyon", and against contact terms by monodromy and growth. This concerns gluon trees only: it does not show that the full theory is supersymmetric. Monodromy at all n is still the strong, stringy assumption, and D ≤ 10 is assumed, since F A^YM is then known to be a string amplitude.

**Checks (`allgluon.py`).** Lemma C at n = 4, 5, 6: the BCJ coefficients of non-adjacent orderings fall like 1/z. The orbit dimension 8 at a random point. For 10D Yang-Mills itself the growth is z for adjacent and z⁰ for non-adjacent pairs (`attack34/boost10.py`). Everything else is by hand, not in Lean, not reviewed. Novelty has not been checked yet.

### Where monodromy comes from

Theorem 34 assumes string monodromy. Here it is derived from a weaker statement: that some linear relations exist, with unknown coefficients.

**Setting.** Colour-ordered trees A_n of massless particles, cyclic, with A_n(reversed) = (−1)^n A_n, an antisymmetric A_3 and massless poles as in M2. For fixed (2, 3, ..., n) there are n − 1 places (slots) to insert leg 1. The momenta are such that the s_ij used below are independent (D = 10 is enough for every n; see step 2).

**Hypothesis (R).** For every n ≥ 4 the n − 1 insertions of leg 1 obey exactly two independent linear relations. Their coefficients depend on the s_ij only, by one rule for all labels and all states. Write them as Σ_k r_k A_n(1 in slot k) = 0 with r_k ∈ C², fixed up to a common GL(2). Neighbouring r_k are independent at generic points. Ratios of r's are meromorphic, and regular at generic points of the loci used below: one or two vanishing channels {1} ∪ B with |B| ≥ 2. (At s_1i = 0 they have poles even in field theory.) On two crossing channels this also means no 0/0: the limit does not depend on the direction.

In field theory the two relations are U(1) decoupling and the fundamental BCJ relation; in string theory they are the real and imaginary part of monodromy. (R) says how many relations there are, not what they are.

**Theorem 39.** Under (R) there is one complex constant κ², the same for all n, such that up to GL(2) r_k = (cos κΣ_k, sin(κΣ_k)/κ), where Σ_k is the sum of s_1j over the legs before slot k. For κ² > 0 these are the string monodromy relations with α' = κ/π, for κ = 0 the field-theory ones (U(1) decoupling and BCJ, r_k = (1, Σ_k)). Other κ² are a continuation of these; reality of the amplitudes would leave only κ² < 0 among them, and Theorem 40 excludes them all.

*Proof.* Write σ_j = s_1j, with Σσ_j = 0. For neighbouring legs i, j let r, r', r'' be the vectors of the slots before i, between i and j, after j. Two of them are independent, so r'' = −u r + v r'. Let T be the 2 × 2 matrix that takes (r, r') to (r', r'').
1. *Restriction to a block.* Let B be a block of neighbouring legs. At s_{1B} = 0 the insertions of 1 inside B or at its ends have a pole, and the residue is the sum over states h of P of A(1 in B, P_h) A_h, where A_h is the same for all these slots. The coefficients r_k do not depend on states, and the A_h can be varied independently through the states of the other legs. The other insertions have no pole. So the r_k of the slots of B give two independent relations for the amplitudes with legs 1, B, P. By (R) these are all the relations there. So u and v for legs i, j inside B equal those of the (|B|+2)-point problem.
2. *u and v depend on σ_i, σ_j, s_ij only.* Take legs i, j in an n-point problem. The slots are in cyclic order, so P can be chosen as the leg after j. The problem is then a block B = (C, i, j). Put it in an amplitude with n + 2 legs, next to a leg k and two more legs, and let B' = (i, j, k). Apply step 1 to B at generic points of s_{1B} = 0, and to B' at generic points of s_{1B'} = 0. The two channels cross, so step 1 does not apply on both at once, but by the regularity in (R) both results restrict to s_{1B} = s_{1B'} = 0. So u, v of the n-point problem equal those of the 5-point problem B'. The kinematics of C and of k can be varied separately at fixed σ_i, σ_j, s_ij. So both sides depend on these three only: T = T(σ_i, σ_j, s_ij), the same for all n.
3. *They do not depend on s_ij.* Take n = 6. Going once around the five slots gives the identity: the product of T(σ_j, σ_{j+1}, s_{j,j+1}) over the five neighbouring pairs of the cycle (2 3 4 5 6) is 1. The σ_j (four free) and the five s_{j,j+1} are nine independent variables, all there are at six points. Vary s_23 alone: the other factors do not change, so T(σ_2, σ_3, s_23) does not. Hence T = T(σ_i, σ_j), and it can be read off at σ_i + σ_j + s_ij = 0, where by step 1 it is given by four points.
4. *Four points.* Here (R) leaves one solution (x_1, x_2, x_3) = (A(1,2,3,P), A(2,1,3,P), A(2,3,1,P)) up to a factor. By the common rule for labels, cyclicity and reflection, x_1 : x_2 : x_3 = G(σ_3) : G(ρ) : G(σ_2) with ρ = −σ_2 − σ_3, where G(a) may still depend on the other two arguments. So u = x_1/x_3 and u(σ, τ)u(τ, σ) = 1.
5. *G is a function of one variable.* det(r', r'') = u det(r, r'), so around the cycle u(σ_2,σ_3)u(σ_3,σ_4)u(σ_4,σ_5)u(σ_5,σ_6)u(σ_6,σ_2) = 1 whenever Σσ = 0. Fix σ_3 = b, σ_6 = e, σ_4 + σ_5 = m, and so σ_2. Then u(b, c)u(c, m−c)u(m−c, e) does not depend on c. Compare two values of b: u(b, c)/u(b_0, c) does not depend on c. So u is a function of b times a function of c, and with u(σ,τ)u(τ,σ) = 1 it is ±φ(τ)/φ(σ). The minus sign would make the product around the five slots −1. By the labels, x_1 : x_2 : x_3 = φ(σ_3) : φ(ρ) : φ(σ_2).
6. *Functional equation.* Scale the r's so that neighbouring determinants are φ(σ_j). The three-term relation gives det(r, r'') = ψ(σ_i + σ_j) with ψ(x) = −φ(−x). For the first four of the five slots, with legs x, y, z between them, the Plücker identity and the relation around the back of the cycle give

       ψ(x+y) ψ(y+z) = φ(x) φ(z) + φ(y) φ(x+y+z).

   At σ_2 = 0 A_3 is antisymmetric, so there x_1 = −x_2 and x_3/x_1 = 0: φ is regular at 0 after scaling, and φ(0) = 0. At y = 0 this gives ψ(x)ψ(z) = φ(x)φ(z), so ψ = ±φ. The derivative in y at y = 0 is then φ'(x)φ(z) + φ(x)φ'(z) = φ'(0) φ(x+z). If φ'(0) = 0, φφ is constant and φ = 0. So φ'(0) = 1 after scaling, φ is odd, and applying ∂_x − ∂_z gives φ''(x)φ(z) = φ(x)φ''(z). So φ'' = −κ²φ: φ = sin(κx)/κ, x, or the sinh.
7. *All n.* By steps 2 and 3 T is this one for every n. The recursion r'' = −u r + v r' with u, v from sin(κx) is solved by the real and imaginary parts of the phases, and it has one solution up to GL(2). ∎

**Theorem 40 (10D, 16 supercharges, monodromy not assumed).** Let A_n be trees of the 10D vector multiplet that obey (R), M2 with all poles at real s_I, M3 and M4, with −s_12 in the exponent of M4 replaced by −(κ/π)s_12, κ = +√κ² for κ² > 0, and by 0 otherwise. Then all A_n are those of super-Yang-Mills, or all are those of the open superstring with α' = κ/π.

*Proof.* κ² > 0 is Theorem 34 in units κ = π. If κ = 0, A obeys BCJ, and the steps of that proof hold with F = 1: every channel is non-planar in all orderings of some basis, so there are no massive poles; the massless ones are those of SYM; steps 4 and 5 remove the rest. If κ is not real, four gluons are enough, and M4 is not needed. Put the momenta in a four-dimensional subspace and take constant polarisations orthogonal to it, ε_1 = ε_2 = e_5, ε_3 = ε_4 = e_6. Then A_4^YM(1234) = 2u/s and A_4^YM(1324) = 2. The relations give sin(κs) A_4(1234) = sin(κu) A_4(1324). Let t_0 = π/κ, which is not real. Near (s, t) = (0, t_0) neither t nor u is real, so A_4(1324), whose poles are at real t or u, is holomorphic there. So the residue of A_4(1234) at s = 0 is −sin(κt)/κ · A_4(1324), which vanishes at t = t_0. But by M2 it is −2t, which does not. ∎

**Proposition 41 (minimal rank and (R)).** Minimal rank at n points means that the orderings of A_n span at most (n−3)! dimensions over the functions of the s_ij.
- (a) At n = 4 and 5 minimal rank gives the number of relations in (R).
- (b) At every n the n − 1 insertions of one leg span at least n − 3 dimensions, if D ≥ 5 and the residues at s_12, ..., s_{1,n−2} are linearly independent as functions of the external states, also where all these s_1j vanish together. So (R) says that this rank is the smallest that factorisation allows. It is minimal rank for one leg.
- (c) (R) for all n gives minimal rank for all n.
- (d) At n = 6 minimal rank does not give (R), even together with relabelling symmetry, field-theory amplitudes at four and five points, and correct massless poles.

*Proof.*
- (a) (n−3)! = n − 3 for n = 4, 5, so with (b) the rank of the insertions is n − 3.
- (b) At s_1j = 0 the residue of the n − 1 insertions is c_j v_j, where v_j has +1 and −1 in the two slots next to j, and c_j depends on the states. The channels s_12, ..., s_{1,n−2} are pairwise incompatible, so an amplitude is Σ_j c_j v_j/s_1j plus less singular terms. In a minor with n − 3 columns (different states) the coefficient of ∏ 1/s_1j is a minor of the v_j times det c_j(state l), and v_2, ..., v_{n−2} are independent. The common zero of the s_1j exists for every n: choose p_1 first, then null p_2, ..., p_{n−2} orthogonal to it, then p_{n−1} and p_n. For D ≥ 5 no other channel vanishes there; in D = 4 some always do. For Yang-Mills and the open superstring the bound holds in every D ≥ 4, by an induction at ⟨n−1, n⟩ = 0 in helicity variables (`../independent/review39/REVIEW.md`, item 2).
- (c) Theorem 39 and the known count for the monodromy or BCJ relations.
- (d) Take A'(α) = A(α) + λ (∏_I s_I) Σ_k s_{α_k α_{k+1}}² A(α with α_k and α_{k+1} exchanged), A the field-theory amplitudes and I all 25 channels. The product cancels every pole of the added term, so this is a contact term. The map is linear in A and invertible for small λ, so the rank stays 6. The insertions of leg 1 have rank 5 instead of 3 (`minrank.py`; exact modulo a prime in `../independent/review39/check_prop41.py`). Applied to both orderings of the bi-adjoint scalar amplitudes it gives a local, symmetric, rank-6 matrix that is not the inverse of a string kernel. ∎

So the six-point relations are not fixed by minimal rank at n ≤ 6 beyond some order. The example starts 27 powers of s_ij above field theory. This does not contradict arXiv:2212.13998 and arXiv:2302.04895, which work at low order at six points and make their main claim about four.

**Proposition 42 (seven points).** For a suitable symmetric polynomial F ≠ 0 of the six-point s_ij, the example of (d) with λ replaced by λF extends to seven points: there is A'_7 with rank at most 24, relabelling symmetry, simple poles only, and the residues A_3·A'_6 and A_4·A_5 on all of them. So minimal rank at n ≤ 7 does not give (R).

*Proof.* Let R be the polynomials in the seven-point s_ij, m_0 the bi-adjoint matrix, and N the matrix whose columns are the KK and BCJ relations, so m_0 N = 0. Its generic rank is 360 − 24 = 336. Let X be the exchange operator of (d), c_6 the product of the 25 channels, and ι_ij the map that inserts the pair (ij) for the leg P (i before j minus j before i). We look for a matrix B with BN = 0 and with poles only at s_ij = 0, where the residue is R_ij = F c_6 ι_ij X m_0^(6) ι_ij^T. Then m_0 + λB still annihilates N, so its rank is at most 24. With A_7 = m_0·(numerators), A'_7 = (m_0 + λB)·(numerators) has the residues wanted; BN = 0 makes it independent of the choice of numerators. The three-particle channels are not deformed.
1. *The obstruction.* c_6 cancels all poles of m_0^(6), so R_ij is polynomial on s_ij = 0. Extend it to a polynomial, and put B_0 = Σ R_ij/s_ij. Since R_ij N = 0 at s_ij = 0, B_0 N is polynomial. We need a polynomial matrix Q with (B_0 + Q)N = 0. Row by row this says that the class of B_0 N is zero in M, the torsion submodule of R^m/im N^T for the full matrix N. (The class is torsion, since B_0 has rational entries.) A class is zero if it is zero locally at every point. Near a given point it is enough to solve for 336 columns that are independent over the rational functions, since the others then follow; the choice may depend on the point. Averaging over relabellings then makes B equivariant under them.
2. *Points with dim V_7 = 24*, V_7 the solutions of the relations. Some 336 columns of N are independent there, and they generate all relations over the rational functions. For them the equation can be solved locally. So there is no obstruction.
3. *Where dim V_7 > 24 over generic six-point momenta.* V_7 is dual to the top cohomology of the Aomoto complex of M_{0,7} with weights s_ij. By Cohen, Dimca and Orlik (arXiv:math/0210409, Theorem 1; for the Aomoto complex rescale the weights to be small and use Esnault, Schechtman and Viehweg) its dimension is |χ| = 24 if there are legs a, b, m such that no vanishing channel has a and b on one side and m on the other. Fix generic momenta for (P, 3, ..., 7) and s_12 = 0. The other channels that can vanish are the 30 that separate 1 from 2, hyperplanes in the four remaining variables. They have 18922 strata, 140 up to relabelling. In all but two a triple a, b, m exists, and the rank computed at a random point of each type is 24 (`extend7.py`). The two are the **stars** s_1j = 0 for all j and s_2j = 0 for all j, where dim V_7 = 30.
4. *At a generic point of the star I = (s_12, ..., s_17) the class is zero.* (i) I·M = 0 there: the relations have rank 330 at the star. Take 330 independent ones, and add the six that say Σ_k (s_12 + ...)A(1 in slot k) = 0 for six orderings of the rest. The 30 insertions are coordinates on V_7 there (`extend7.py`), so the entries of these six relations are five independent linear forms each, in separate variables, and generate I·R^6. After the 330 are eliminated, which is possible over the local ring, M = (R/I)^6. (ii) So F c_6 and the s² in X may be replaced by their common values on the star. (iii) The exchange of neighbours a, b in the six-point ordering x a b y lifts to the insertions of leg 1: with slots (xb, ba, ay) after and (xa, ab, by) before, send the basis columns e_xb → e_xa, e_ay → e_by, e_ba → e_xa − e_ab + e_by. This constant map L takes ι_1j to ι_1j for every j. So the class is that of L Σ_j ι_1j m_0^(6) ι_1j^T N/s_1j, up to the factor. The sum is m_0 N = 0 minus terms regular at the star times N. So the class is zero.
5. *The rest.* Consider tuples (a_ij) of polynomials, one for each pole, and the class of B_0 built with a_ij in place of F. Let K be the tuples with class zero, and 𝒜 the tuples for which the a_1j agree modulo the star ideal of leg 1, and likewise for every leg. K contains s_ij in place ij, since that gives no pole. By step 4 𝒜/(𝒜 ∩ K) vanishes at generic points of the stars. By step 3 its support Z, cut with s_ij = 0, does not cover the six-point momenta of (P, ...) for any ij. So there is a symmetric F ≠ 0 that vanishes on all these images. Let J be the annihilator of 𝒜/(𝒜 ∩ K). A power of F lies in J + (s_ij) for each ij, so for large r the tuple of F^r is u + k with u ∈ J^q R^21, q as large as we like, and k a tuple of multiples of s_ij, which lies in 𝒜 ∩ K. The tuple of F^r is in 𝒜, because all six-point momenta agree on a star. So u ∈ 𝒜 ∩ J^q R^21 ⊂ J𝒜 ⊂ K by Artin and Rees. So F^r has class zero. ∎

The proof gives no explicit F, and its degree can be large. The example is a mathematical one: nothing is claimed about its high-energy behaviour, which is bad.

**Checks.** `extend7.py`: the strata, the ranks 24 and 30, and the 30 coordinates, exact modulo a prime at random six-point momenta, two seeds. The rank inside a positive-dimensional stratum rests on the cited theorem, the sampled points agree with it. `star7.py`: step 4 directly, to first order around the star. Each pole s_1j alone is obstructed, their sum is not, with and without a momentum-dependent prefactor. So step 3 is a computer enumeration at random momenta; the other steps are by hand.

**Open:** whether minimal rank for *all* n gives (R). Eight points need a new F, which changes the example at six and seven, and at ten points terms of order λ² appear. So the argument does not simply repeat. It is also untested when four- or five-point amplitudes are deformed, which is the case the papers above study: they find four-point deformations excluded at low order. Proposition 44 shows what a proof would need.

**Proposition 44 (no finite number of legs is enough, and what growth adds).**
- (a) Let n = 6, 7 or 8. There are amplitudes with minimal rank at every number of legs up to n, field-theory amplitudes below n, correct poles, and (R) false at n.
- (b) Let A_n be trees with 16 supercharges that obey M2 to M4 (β < 2, slope 0), have no massive poles and are rational in the momenta, with M4 for some adjacent pair of legs in every ordering. Then they are those of super-Yang-Mills. No relation between orderings is assumed. (M4 for the pair 1, 2 alone would leave the ordering (1, 3, 2, 4) free.)

*Proof.* (a) Take A'_n = (1 + λ c_n X)A_n with c_n the product of all channels, as in Proposition 41(d). It is a contact term and invertible, so the rank stays (n−3)!. The insertion rank is n − 1 instead of n − 3 (`contact.py`). (b) Induction on n. Below n the amplitudes agree, so Δ = A_n − A_n^SYM has no poles, and it is rational. So along the boost it is a Laurent polynomial in z. M4 and Lemma A, applied for z → ∞ and with the null directions exchanged, leave powers strictly between −2 and 2 in every ordering, for its adjacent pair. Step 5 of Theorem 34 uses only this and supersymmetry, one ordering at a time, and gives Δ = 0. ∎

So (R) at n can only come from minimal rank at more than n legs. The construction (a) works in form at every n, so a proof would have to show that a new contact term at *any* n is obstructed further up; the rank was checked for n ≤ 8 only. In field theory the growth condition removes all such terms at once, by (b). With massive poles (b) does not apply: the massive residues of A_n are not known from fewer legs, and M4 bounds an ordering only on one side, the other side being reached through the relations. Part (b) is close to known: with maximal supersymmetry this growth makes the supersymmetric BCFW recursion valid (arXiv:0808.1446), which already implies it.

**Proposition 45 (soft growth does not help at a finite number of legs).** For every n_0 ≥ 4 there are amplitudes A'_n, n ≤ n_0, with minimal rank and M2 to M4, that are the superstring's for n < n_0 and not for n = n_0.

*Proof.* Let Q be the product of the planar s_I of an ordering, and J_N the disk integral of its u-variables, J_N = ∫ Ω ∏_I u_I^{s_I + N}, with Ω the canonical (Parke-Taylor) form. Put A' = A + ε Q J_N A^SYM at n_0 legs, each ordering with its own Q, J_N and A^SYM.
- *Poles and symmetry.* J_N has poles only at planar s_I = −N, −N−1, .... Q removes the poles of A^SYM. So no massless residue changes and there is no tachyon. Q and J_N are cyclic, reflection symmetric and functions of the s_I, so supersymmetry holds.
- *Rank.* Every ordering, A and the new term, is a combination of the (n_0−3)! independent SYM amplitudes, with coefficients that depend on the s_I only. (At one n this is automatic for any G(s_I) A^SYM. The bootstrap of arXiv:2212.13998 also demands locality at each order and more legs, which this does not test.)
- *Growth.* Under the boost of 1 and 2, the integral J_N is dominated by u_12 ~ 1/z, as F is in step 4 of Theorem 34. It is O(z^{−s_12−N}), and for Re z ≥ a it is bounded: there s_I = c z + b + d/z with c, d ≥ 0, 0 < u_I < 1, and Re(d/z) ≥ 0 may be dropped, so |J_N(z)| ≤ ∫ Ω ∏ u_I^{c Re z + b + N}, which is at most its value at Re z = a. Q has degree n_0 − 3 in z and A^SYM is O(z). So the new term is O(z^{n_0−2−N−s_12}), below any bound of M4 for N large. The u_I are cross-ratios, so the factor ∏ u_I^N shifts the exponents s_ij by integers. By L3, J_N is then a rational combination of the entries of F in the same row, and the strip bound of step 4 carries over. The ordering with 1 and 2 exchanged is the same statement after relabelling.
- It is not the string: the new term does not vanish. It also breaks monodromy, since otherwise step 1 to 5 of Theorem 34 at n_0 legs would give A' = A. ∎

So the target "minimal rank and soft growth give strings", which we had hoped to prove, is **false when imposed up to any finite n**. Massive levels leave room for such "satellite" terms, and M4 does not see them. At four points they are well known. What removes them in Theorem 34 is monodromy, and in Theorem 39 the relations of (R) at n + 2 legs. For all n together the question is open, and by this proposition growth adds nothing to it one n at a time: a proof must show how a satellite at n_0 legs fails at more legs. Positivity and factorisation on massive poles were not imposed here.

*Satellites for all n, and what excludes some of them.* For scalars, Gross (Nucl. Phys. B 13 (1969) 467) multiplied the Koba-Nielsen integrand by functions P_n(u) that factorise for every n, so massless factorisation for all n does not remove satellites by itself. We have not checked the rank of those amplitudes. For gluons, inserting P_n(u) in a form with minimal rank seems to create massless poles in non-planar channels; we did not find a version that works. Basile, Remmen and Staudt (arXiv:2603.04485) show that positivity at four, five and six points forbids the simplest family of Gross from changing the four-point amplitude. So the more promising target is **minimal rank for all n together with positivity**, not with growth alone. Proposition 49 supports it: positivity removes our own satellites at six points.

**Proposition 49 (positivity removes the six-point satellites).** Let A'_6 = A_6 + ε h Q J_N A_6^SYM as in Proposition 45, with h any non-zero polynomial in the planar s_I with the symmetries of Q. If N is large enough (depending on deg h), A'_6 violates unitarity for every real ε ≠ 0, of either sign.

*Proof.* Take the complex scalar X of the vector multiplet and the ordering (X X X | X* X* X*). At the pole s_123 = −N the residue is a hermitian kernel on states L = (p_1, p_2, p_3) of three massless X with total mass² N, and unitarity makes it positive.
- *The satellite kernel.* At its first pole the residue of J_N is J(s_12, s_23) J(s_45, s_56) with J(a, b) = B(a+N, b+N). So the satellite's kernel is a constant times f(L) K(L, R) f(R), f = s_12 s_23 J(s_12, s_23), K = h s_34 s_61 s_234 s_345 A_6^SYM. X X has charge 2 and XXX charge 3, so A_6^SYM has poles only in the four channels that cross the cut, s_34, s_61, s_234 and s_345, at most three at a time. Hence K is a polynomial.
- *Zero diagonal.* At R = L (p_4 = −p_3, p_5 = −p_2, p_6 = −p_1) all four crossing channels vanish, and every term of K keeps at least one of them. So K(L, L) = 0. A hermitian kernel that is not zero and has zero diagonal takes both signs.
- *The string cannot compensate.* At level N the string's left amplitudes are ∫ u^{s_12} (1−u)^{s_23} times a Laurent polynomial in u and 1−u of degree at most N + O(1): B(1+s_12, 1+s_23) times a polynomial, over at most N + O(1) of the factors s_12 + s_23 + k, k = 2, 3, .... In f all the factors up to k = 2N − 1 occur. If f v, with v in the span V of the functions K(·, R), were such an amplitude, v would vanish on N − O(1) surfaces s_13 = const. In the rest frame these are values of the energy E_2. The average of |v|² over rotations is a polynomial in E_1, E_2 of bounded degree, so for large N v = 0. So fV and the finite-dimensional space of string amplitudes meet in 0 only.
- *Conclusion.* So there are finite combinations of three-particle states that no string state of level N couples to, and that act on V as any functional we like. On them the residue is ε times K, which has both signs. ∎

So a satellite must come with new states of positive norm, and multiplying by all channels, which protects the massless poles, forces zero norm for three particles in the forward configuration. This excludes the family used in Proposition 45 for n_0 = 6, not every satellite: a term that keeps some massless poles, or new terms at 5 and 6 points together, is not covered. For even n_0 > 6 the same diagonal argument looks right but was not written out; for n_0 = 4 it does not apply. (`satpos.py`: K for h = 1 has rank 36, zero diagonal to 1e-15, 20 positive and 16 negative eigenvalues, two seeds. The independence from the string's states is by hand.)

**What (R) says physically.** Put the n − 1 other gluons between different branes, so that only the ordering (2, ..., n) contributes. Leg 1, taken neutral, couples to the n − 1 branes with charges h_k, and the amplitude is Σ_k h_k A_n(1 in slot k). (R) says that for the emission of one neutral gluon the number of independent amplitudes is n − 3, the smallest that factorisation allows (Proposition 41(b)). Overall charge decoupling is one of the two relations at low energy. So (R) is a statement about one process, not only about a kernel.

**What this buys.** The worldsheet input of Theorem 34 is replaced by a count: two relations among the insertions of one leg. The phases, their linearity in s_ij, the common α' for all n, and with Theorem 34 the evenly spaced spectrum all come out. The only alternative left is Yang-Mills itself.

**Limits.** (R) is still an assumption, and it is not the minimal-rank condition of the KLT bootstrap (at most (n−3)! independent orderings). It is stronger: it implies minimal rank, and at six and seven points minimal rank does not imply it (Propositions 41 and 42). (R) also assumes regular coefficients at the loci of step 2. This is automatic near zero momentum if the r_k are analytic there with the field-theory relations as leading terms; approaching those relations is not enough. The review calls (R) "unknown-phase monodromy": it does not contain the phases, but the collapse to two relations for all n, coefficients that depend on the s_ij only, and regularity where two channels cross already carry much of the disk's structure. Theorem 40 inherits M4 and is stated in 10D only; in 4D the s_ij are not independent.

**What is new and what is not.** Elvang and collaborators found the phenomenon (arXiv:2212.13998, arXiv:2302.04895, after arXiv:2106.12600). In effective field theories of a bi-adjoint scalar, minimal rank or BCJ on the other ordering forces monodromy at four points. They checked this order by order: to 10 derivatives directly, to 36 with field-theory relations on one side, and to low order at five and six points. They saw that six points are what does it. At four points the differential equation φ'' = −κ²φ and string monodromy were also derived to all orders in 2026 from six-point consistency with 4D N = 4 supersymmetry (arXiv:2609.25025, arXiv:2610.02124). New, as far as we and the referee found: the derivation for all n and without supersymmetry under (R), and the use in a uniqueness theorem for all n. Their hypothesis is weaker than (R). The search was not exhaustive.

**Checks (`monodromy.py`).** The count of independent variables in step 3. Closure around the five slots holds for sin, sinh and x to 1e-9 and fails for tan, tanh, x − x³/6 and sin x + 0.001x⁵. The functional equation solved as a power series to order 9 leaves only κ². Phases solve every three-term relation for n = 4 to 9. The steps themselves are by hand. Not in Lean. Refereed (`../independent/review39/`).

### The combined statement

**Theorem 43.** Take colour-ordered tree amplitudes of gluons in D = 10, gauge invariant, for all n. Assume
1. *counting:* the insertions of one gluon into a fixed ordering obey exactly two linear relations, (R);
2. *no tachyon, and Yang-Mills at low energy:* N2, with all poles at real s_I;
3. *softness:* M4 for all polarisations and complex boosts. The slope need not be given: O(z^b) with one b < 2 for all 0 < s_12 < δ is enough. The other clauses of M4 stay (power bound in the half-plane, finite order in the strip, both null directions, every adjacent pair), at the same s_12;
4. *reflection:* A_n(reversed) = (−1)^n A_n.

Then all A_n are those of Yang-Mills theory, or all are the gluon amplitudes of the open superstring, with one α' = κ/π. With 16 supercharges the same holds for the whole vector multiplet. If M_n is built by KLT from two such halves, with the standard field-theory kernel (κ = 0) or the standard string kernel (κ > 0), M_n is the tree amplitude of gravitons, B-fields and dilatons in N = 0 supergravity, or in the type II superstring, for all n. (The relations of the halves do not fix the kernel: it can be multiplied by any symmetric function of the s_ij.)

*Proof.* Theorem 39 gives the relations. For κ² > 0 use Theorem 35. For κ = 0 there are no massive poles, as in Theorem 40. So Δ = A − A^YM is holomorphic, obeys KK and BCJ and has the powers of z required in the proof of Theorem 35, which gives Δ = 0. Other κ² are excluded by the four-point argument of Theorem 40, which uses gluons only. The multiplet is Theorem 40. For M_n the two halves share κ, because the kernel does; use KLT for field theory or strings, as in Corollary 36. ∎

*The slope is not an input* ([attack100](../independent/attack100/report.md), rechecked). M4 has the bound z^{β − (κ/π)s_12}, which ties the slope to the constant in the relations. Assume only O(z^b), b < 2, for small s_12 > 0. The kinematic region can be scaled down, so this is an open set. There B = F^{-1}A is O(z^{b + (κ/π)s_12}), still below z² for small s_12. So the Laurent coefficients of B of power 2 and more vanish on an open set, hence everywhere. The rest of the proof is unchanged. Only the intercept matters.

*Assumptions that the short names hide.* All poles are planar (without this heterotic single-trace gluons satisfy the list). Massless poles exchange gluons only, with the Yang-Mills vertex, so no F³. The coefficients in (R) follow one regular rule for all labels. The growth bound holds for complex boosts, and for n ≥ 5 its region contains no real Lorentzian momenta. Poles are simple and at real masses.

The same argument removes the slope from Theorem 35 and from the softness condition of Theorem 59.

*Input and output.* Not assumed: strings, a worldsheet, supersymmetry (for the gluons), monodromy phases, a massive spectrum, a common α'. All come out. Assumed, and strong: (R) for all n, growth under complex boosts, tree level, D = 10. The gravity part assumes the two halves. Neither the critical dimension nor unitarity is derived; positivity is not used. Theorem 59 replaces the assumption that massive poles are planar by finite spin. The proof rests on Theorem 35, which survived a hostile review (attack100), and on Theorems 39 and 40, which are refereed. No earlier version was found. Boels and Hansen ([1402.6356](https://arxiv.org/abs/1402.6356), section 5) proposed in 2014 nearly the hypotheses of Theorem 35 as a definition of the open-string S-matrix and said that a proof was lacking. Barreiro and Medina ([1310.5942](https://arxiv.org/abs/1310.5942)) get A = F A^YM for 5 to 7 gluons from gauge invariance and the absence of (ε·k)^n terms. Ratings of the review: Theorem 35 5 (novelty 4.5), Theorem 43 5.5 (novelty 5). A second review ([attack104](../independent/attack104/report.md)) confirmed both improvements and left these ratings unchanged. The nearest are arXiv:2612.00152, which fixes the scalar disk integrals for all n from zeros, a monotonicity condition and softness at four points, and arXiv:2610.27084, which singles out the Veneziano amplitude at four points by extremality plus softness. The gravity part follows from the gluon part by standard KLT.

### Gravity

Closed strings have no orderings, so there is no monodromy to assume for the graviton amplitude M itself. Known replacement: the KLT formula M = Σ A_L S_α' A_R, which builds M from two "chiral halves" with open-string orderings. (At four points arXiv:2302.04895 finds, in an effective-theory bootstrap, that the amplitudes such a map accepts obey string monodromy or field-theory BCJ.)

**Corollary 36.** Let M_n = Σ A_L S_α' A_R for all n, and let each half obey (N) of Theorem 35 with the same α'. Then M_n is the type II superstring's tree amplitude of gravitons, B-fields and dilatons for all n.

*Proof.* By Theorem 35 each half is the superstring's gluon amplitude, and KLT is then the known closed-string formula. ∎

This is short because the assumption is strong: it is about the halves, not about M. The heterotic string shows that something about the halves is needed. Its M has no tachyon, but one half has a tachyon pole that the kernel cancels, and it is not type II.

**Proposition 37 (four points, 32 supercharges).** Let M_4 come from two halves with 16 supercharges each that obey M1 to M3 at n = 4. No growth of the halves is assumed. Let M_4 be O(z^{β − 2s_12}) with β < 4 under the boost of M4, bounded by a power for complex z away from its poles. Then M_4 is the Virasoro-Shapiro amplitude (which has β = 2).

*Proof.* By steps 1 to 3 of Theorem 34 each half is the string's times an entire symmetric function that equals 1 where stu = 0. So M_4 is the Virasoro-Shapiro amplitude times b = 1 + stu h, h entire and symmetric. At fixed s the growth bound makes b a polynomial in t of degree < 2. If h ≠ 0, stu h has degree ≥ 2. So h = 0. ∎

**Theorem 46 (gravity directly, field-theory branch).** Let M_n be trees of the multiplet with 32 supercharges (4D N = 8, or 10D type II), permutation symmetric, supersymmetric and rational in the momenta, for all n. Let their only poles be massless ones that factorise on this multiplet, with M_3 that of supergravity. Under the boost of M4 for any two legs let M_n = O(z^β) with β < 4. Then M_n is the supergravity tree amplitude for every n. Nothing is assumed about KLT or halves.

*Proof.* Induction on n.
- *Growth of supergravity.* Write KLT as M = Σ A(p, σ, 1, 2) S[σ|ρ]_p Ã(p, ρ, 2, 1) with p one of the other legs. S depends only on the momenta of p and σ, so not on z. By Lemma A each factor is O(z), so M_n^SG = O(z²) for all states.
- *Difference.* Δ = M_n − M_n^SG has no poles (at n = 4 use the ratio, as in Theorem 34). It is rational, so along the boost it is a Laurent polynomial in z. The bound and its mirror image leave powers strictly between −4 and 4. So the pair enters with spin below 4 only.
- *Supersymmetry.* Step 5 of Theorem 34 with 32 supercharges: the states of the pair are the sum over l of C ⊗ V_l, C now the 2^16-dimensional module, which contains spin 4 (in 10D the weight (4,0,0,0)). So every summand contains spin ≥ 4, and Δ = 0. ∎

The bound is sharp: the R⁴ term is stu M^SG at four points and grows like z⁴. In substance this is known: with maximal supersymmetry such growth makes the recursion of arXiv:0808.1446 valid, and the recursion fixes everything from M_3. The proof here also covers 10D.

**Why the string branch does not follow.** With massive levels the difference keeps unknown massive poles. For open strings the relations between orderings remove them. A graviton amplitude has no orderings, so nothing replaces that step, and growth alone fails:

**Conditions on M alone are not enough at four points; this is known.** Arkani-Hamed, Huang and Huang (arXiv:2012.15849) multiply the Virasoro-Shapiro amplitude by 1 + ε stu/((1−s)(1−t)(1−u)), with massive poles at s = −1, −2, ... here. For 0 < ε < 1 this has the string's spectrum, positive norms and the same Regge behaviour. They suggest that only higher points can exclude it. In the terms used here, a half then has a pole at s = 1, a tachyon, hidden by the zeros of the kernel.

**Remark 38 (what six points say about ε).** For the 4D N = 8 multiplet, arXiv:2607.14230 and arXiv:2610.02124 derive a condition on M_4 from tree factorisation of six-point amplitudes. They assume a discrete R-symmetry and "peculiar parity": no Levi-Civita terms for certain scalars. The second paper solves it: M_4 stu ∝ exp[H(s) + H(t) + H(u)] with H odd.
For the deformation, b(s,t,u) b(−s,−t,−u) = 1 is then necessary, and the left side minus 1 is proportional to ε(ε − 2)(stu)². So **only ε = 0 and ε = 2 pass**. At ε = 2 the factor is ∏ (1+x)/(1−x) over x = s, t, u: it removes the first massive level. The new lowest level is s = −2, with residue ∝ 4 − cos²θ, a state of negative norm. So under those assumptions the deformation is excluded for every ε ≠ 0. Peculiar parity is not known to be necessary, so this is not an exclusion from consistency alone.

*Which spectra pass.* With H as above and simple poles at s = −m only, m in a set P of masses squared, M_4 is a product over P (both papers). The residue at s = −m is a polynomial in t, up to a zero-free factor, exactly if P + m ⊂ P: a pole at t = −x is cancelled only by the zero from x + m. So finite spin at every level means that **P ∪ {0} is closed under addition**; {2, 3, 4, ...} is the case ε = 2. By Proposition 61(a) P is then one unit times the whole numbers, with finitely many missing. Finite spin alone does not give exactly even spacing, although arXiv:2607.14230 says so; positivity is needed too, as in arXiv:2610.02124: any other P gives the lowest residue a zero at t > m_1, where a positive sum of Gegenbauer polynomials has none.

**What is new and what is not.** The deformation, the six-point condition, its solution, the product form and the uniqueness given finite spin and positivity are all published. A public solution note (OpenRSI physics-commons issue 1460, December 2026, machine-written and unrefereed) also claims P + m_1 ⊂ P, from five and six points; nothing here uses it. We did not find Corollary 36, Proposition 37 or the statement about ε = 0, 2 in the papers searched; all three are short. The search was not exhaustive.

**Proposition 47 (even spacing from a Gamma-function form).** Let M_4 = (polarisations) · F(s,t,u) with s + t + u = 0 (here with poles at s = +m²), F symmetric, with simple poles only at real s, t or u ≥ 0, polynomial residues at the massive ones, and the massless pole of supergravity, F → −1/t² · 1/s. Suppose F is a rational function times exponentials times a finite product of factors Γ(l + θ)^{±1}, l = αs + βt with integer α, β in some unit of mass². If F has infinitely many poles, then up to finitely many levels the masses squared are the multiples of one unit, and F is the Virasoro-Shapiro function of that unit times a rational function. No orderings, halves, positivity or growth are used.

*Proof.* By the multiplication formula take (α, β) primitive. Let A ⊂ R/Z be the classes of the infinite pole ladders in s, and A_0 = A ∪ {0}. On the line s = a + k (a ∈ A) and on s = 0 the residue has finitely many zeros and poles in t. For t → +∞ poles sit at the classes A, one each. So the zero lines l = −θ − k that reach t → +∞ must hit exactly the classes A, once each, for every a ∈ A_0. (There are no zero lines t = const there, they would not cancel.)
- *Only s, t, u occur.* Let a zero family have β ≠ 0 and let p be a prime dividing β, so p ∤ α. At s = 0 it gives the classes −θ/β + Z/β ⊂ A, so A has a non-trivial p-part. Take a ∈ A_0 whose p-part has the largest order p^e, e ≥ 1. If τ and τ_0 are classes of the family at s = a and s = 0, both in A, then β(τ − τ_0) = −αa, so the p-part of τ − τ_0 has order at least p^{e+1}: a contradiction. So β ∈ {0, ±1}. Permuting s, t, u gives the same for α and α − β. This leaves l = ±s, ±t, ±u.
- *A is a group.* So the zeros at t → +∞ are the lines u = −b − k, at t = b − a mod 1, and A = B − a for all a ∈ A_0. With a = 0, B = A; so A + a = A, and the finite set A is a subgroup: A = {0, 1/q, ..., (q−1)/q}.
- The multiplication formula turns the product into Γ(−qs)Γ(−qt)Γ(−qu)/(Γ(1+qs)Γ(1+qt)Γ(1+qu)) times a rational function. Symmetry removes the exponentials. ∎

The rational factor is really there: the ε family above has this form. So a form like this fixes the spectrum but not the amplitude. If F has finitely many poles it is rational, and softness as in Theorem 46 leaves supergravity. The Gamma-function form is a strong technical assumption. A natural one is that F(s+λ, t)/F(s, t) is rational for some λ; by the Ore-Sato theorem that gives the form above up to a factor periodic in s and t, which we did not treat in general.

**Open.** Uniqueness of the string branch for all n from conditions on M alone, and whether the deformation can be continued to five points without peculiar parity.

**Checks (`gravity.py`).** The ε(ε − 2) identity and the factorisation at ε = 2, symbolic. The six-point condition itself at random complex points: it holds to 10⁻¹⁵ for the string and ε = 2 and fails for ε = 1/2 and 1. Closure under addition against polynomial residues for all 128 sets of integers that contain every integer from 8 on. Corollary 36 inherits everything unreviewed in Theorem 35. Not reviewed.

### Gluons that force gravity

Theorems 40 and 43 assume planar poles. The step κ = 0 uses this: field-theory relations then forbid massive poles. At κ = 0 the assumption is needed; for κ ≠ 0 it follows from finite spin (Theorem 58). The single-trace gluon amplitudes of the heterotic string obey the field-theory KK and BCJ relations for all n (arXiv:1401.1218; the relations are integrations by parts of ∏|z_ij|^{2s_ij} against Parke-Taylor factors). So they satisfy (R) with κ = 0, and minimal rank, and they have massive poles, in non-planar channels. **This is a third solution of (R).** What singles it out is that it cannot live without gravity, and this can be shown without strings:

**Theorem 48 (massive single-trace poles with field-theory relations need a singlet spin-2 exchange).** Take the tree-level four-gluon amplitude for SU(N), N ≥ 4, with 16 supercharges, written as t_8F⁴ · f (poles at s = +m²; s, t, u for legs 12, 14, 13):

    f = Σ (Tr 1234 + Tr 4321) a_1234 + Tr 14 Tr 23 · d(t|s,u) + (two more of each).

Assume
1. the single-trace functions a obey the KK and BCJ relations of field theory, with the massless poles of Yang-Mills;
2. unitarity: residues of f are *finite* positive sums of Gegenbauer polynomials in every colour representation (finitely many spins at each mass; needed, see Proposition 54); poles are simple, at a discrete set of masses squared ≥ 0;
3. the only massless states are the vector multiplet, coupled through f^abc, and possibly colour singlets of spin at most 2;
4. softness: t_8F⁴ f = o(s²) at fixed t < 0, for complex s on large contours between the poles, for the single and the double traces, and at t = 0 for a double trace with no pole there.

If the a's have any massive pole, let m_1² be the lowest. Then two gluons exchange a colour singlet in d(t|s,u) at a mass squared **below** m_1², with leading behaviour t_8F⁴/(t − m²), i.e. spin 2. If all massive states have mass ≥ m_1, this state is massless: a graviton multiplet.

*Proof.* Units: m stands for a mass squared.
1. *One function.* By assumption 1, a_1234 = G/(st), a_1243 = G/(su), a_1324 = G/(tu), G symmetric, G = 1 where stu = 0. (With f positive as in assumption 2 all three carry a common minus sign: like charges repel by gluons and attract by gravity. The proof uses only |c_m|, so the sign is dropped.)
2. *Colour.* On representations in the product of two adjoints whose tensors have no traces and are symmetric (S) or antisymmetric (Λ) in both upper and lower indices, Tr 1234, Tr 1243 and Tr 12 Tr 34 vanish, Tr 14 Tr 23 and Tr 13 Tr 24 are 1 each, and Tr 1324 + Tr 4231 is +2 on S and −2 on Λ. Λ exists for N ≥ 4. Let c_m(t) be the residue at s = m of G/(tu). Then unitarity in S and Λ says that the even partial waves of the residue of d(t|s,u) + d(u|s,t) are at least 2|c_m,l|.
3. *One double trace.* Let T_1, T_2 be commuting diagonal generators with T_1T_2 = 0 (N ≥ 4), T_4 = T_1, T_3 = T_2. All single traces vanish and only Tr 14 Tr 23 is left. So the residue R_m(t) of d(t|s,u) at s = m has partial waves ≥ 0. Its even ones are half those in step 2. Hence R_m(t) ≥ |c_m(t)| for t ≥ 0.
4. *Sum rule.* In this configuration there is no massless pole at s = 0 or u = 0 (f^abc and Tr 12 vanish). Let t_0 ≥ 0 be the lowest pole of d in t and suppose t_0 ≥ m_1 (or no pole). d is symmetric in s and u, so by assumption 4, for t ≤ 0, d = Σ_m R_m(t) [1/(m−s) + 1/(m−u)]. The terms at t = 0 are positive, so by Martin's argument (the Lemma before Theorem 55, a = 1; it is about the ν⁰ term of d, ν = (s − u)/2) the sum converges up to the first singularity in t: Σ R_m(t)/m < ∞ for 0 ≤ t < t_0. If t_0 = m_1 the pole is simple, so the sum is O(1/(m_1 − t)).
5. *The gluon side.* H = G/(su) has residues (t/m) c_m(t) at s = m and at u = m, and H = 1/(su) + Σ_m (t/m) c_m(t) [1/(m−s) + 1/(m−u)] for t < 0. By steps 3 and 4 and |c_m(t)| ≤ R_m(|t|) the sum converges for complex |t| < m_1 and continues H there, and Σ_m |(t/m) c_m| = O(1/(m_1 − t)). So the coefficient of a pole at t = m_1 gets nothing from any finite set of levels, and at most O(1/(M − |s|)) from the levels above M, for every M. It is zero: H has no pole at t = m_1.
6. *Contradiction.* G is symmetric, so it has a pole at t = m_1. H = G/(su) then has one too. So t_0 < m_1. 
7. *Spin.* At t_0 the same estimate, now on Σ R_m [1/(m−s) + 1/(m−u)], gives a residue independent of s. At t_0 = 0 only t → 0⁻ is available, where R_m need not be positive, so the estimate does not apply. There a residue growing with s would be a massless exchange of spin above 2, excluded by assumption 3 (its motivation is Weinberg's soft theorem, from amplitudes with more legs). So the exchange is t_8F⁴ · const/(t_0 − t), which grows like s²: spin 2, in the channel of two colour-singlet pairs. ∎

*In words.* The gluon relations put massive poles in a channel where the two orderings of the exchanged colours differ by a sign. One sign has negative norm unless a double trace, blind to colour, outweighs it. That double trace then has to grow at least as fast as the gluons' own Regge trajectory, which reaches spin 3 at the first massive level. So it reaches spin 2 before the first level, and the only state there can be massless.

*Consequences and limits.*
- With assumption 4 a massless spin-2 exchange that couples to gluons is gravity by the usual soft-graviton argument (Weinberg), which needs more legs. So for four gluons there are three cases for the single traces: no massive poles (Yang-Mills); relations of string type (open string, no gravity needed at tree level); field-theory relations with massive poles, and then gravity. It does not say that the third case is the heterotic string.
- "Massive pole in the single traces" cannot be weakened to "massive states". Single traces of pure Yang-Mills with double traces c(δ_12δ_34 + δ_14δ_23 + δ_13δ_24) P, P the open superstring's four-photon function, have massive coloured states, positive norms (levels 1 to 12 checked, D = 10), finite spins and soft growth, and no graviton (`../independent/attack58/check_ym_plus_photon.py`).
- It does not follow for open strings: there Tr 1324 has no pole at s = m and step 2 is empty.
- The heterotic string sits exactly on the bound. At the first massive level the S states decouple (single trace −2, double traces +2): weakening the double traces by 1% gives negative norms (`forced.py`).
- Assumptions 1 and 4 are strong. 16 supercharges are used to strip t_8F⁴. The size of Newton's constant is not bounded, see Proposition 50.

**What is new and what is not.** Boisvert, Knop and Rastelli (arXiv:2606.09980) study the same amplitudes numerically for SO(N). They report that positivity mixes single and double traces, and that neither coupling has a sum rule of definite sign. They do not assume BCJ, and we did not find the statement there in the sections read. Kaplan and Kundu (arXiv:2008.05477) assume gravity and argue from causality that an elementary particle of spin ≥ 3 outside the gravity sector needs higher-spin states of the gravity sector at or below its mass; so the message of Theorem 55 is theirs, under other assumptions (introduction and section 2 read). Arguments that a trajectory must cross spin 2 are standard in S-matrix theory. arXiv:2610.12318 and arXiv:2612.39162 have a converse from six gluons: any double trace with 16 supercharges needs a graviton pole (see "Six gluons" below). They assume supersymmetry at six points and no positivity for that step; Theorem 48 uses four gluons and positivity. We found no paper with Theorem 48 itself; the search was short. For Proposition 47 the nearest are the product solutions of arXiv:2607.14230 and arXiv:2610.02124 (Remark 38).

**Checks (`forced.py`).** SU(3), SU(4), SO(7), D = 10, levels 1 to 6, all spins, with explicit colour matrices: the full heterotic amplitude is positive in every colour channel, the single traces alone are not, and at level 1 double traces 1% weaker are not. The proofs are by hand, author only.

**How strong must that gravity be?** Let g² be the gluon coupling (G = g² where stu = 0) and K the strength of the graviton pole, d → K/(−t). Units: m_1 is the lowest massive mass squared. The heterotic string has K = g²/m_1 at current-algebra level 1, so the natural guess is K ≥ g²/m_1. From four and five gluons it is false. (With the published six-gluon condition it holds, see Proposition 61.)

**Proposition 50 (no bound from four gluons).** Under the assumptions of Theorem 48, with g² and m_1 fixed, K can be made as small as we like, though never zero when m_1 is a mass gap.

*Proof.* Every assumption is linear or convex in the amplitude, apart from the normalisation G = g², which all members share. Let Het_M be the heterotic amplitude with string scale M and coupling g², and take w·Het_{m_1} + (1−w)·Het_M, 0 < w < 1, M > m_1. The field-theory relations hold, residues are positive, the massless gluon pole is unchanged, softness holds, and the lowest massive level is m_1. In units with m_1 = g² = 1, K = w + (1−w)/M, which tends to 0 as w → 0, M → ∞. K = 0 is excluded by Theorem 48. ∎

**Proposition 51 (five gluons do not help).** (a) The same mixture, taken for every n, satisfies five-gluon factorisation, so the four- and five-gluon conditions together give no bound either. (b) The mixture itself fails at six gluons. (c) If moreover every state of member i couples to a graviton and a gluon with the strength that five gluons fix for the states seen by two gluons, the mixture fails in gh → gh as soon as the K_i differ.

*Proof.* Let A_n^i be the members, weights w_i, and A_n = Σ w_i A_n^i.
- (a) On a massless gluon pole the residue is A_3 A_4^i, with A_3 common, so it is linear in w. The massive states of different members are different species with couplings √w_i. On the graviton pole take K = Σ w_i K_i and √K · A_4(h345) = Σ w_i √K_i · A_4^i(h345). The gluon pole of A_4(h345) at s_34 = 0 then has strength √K g, as it must.
- (b) At s_123 = 0 factorisation asks for Σ w_i a_i a_i' = (Σ w_i a_i)(Σ w_j a_j'), where a_i, a_i' are the four-gluon amplitudes on the two sides. With equal kinematics on both sides the difference is the variance of a_i, so all members agree.
- (c) The strength in question is, by (a), √(w_i K_i/K) times that of the member. The amplitude gh → gh then gets the gluon pole Σ w_i K_i²/K, which should be K. The difference is again a variance. ∎

*Limits.* (b) excludes the mixture, not every completion of its four-gluon amplitude. (c) excludes less: states that couple to gh but not to two gluons are not fixed by five gluons, and an earlier version of this file wrongly scaled them too. With free weights for them, and one extra term, a mixture with K_i/K up to 1.05 has positive gg, gh matrices at levels 1 to 30 and 45 (`../independent/attack58/check_gh_repair_mp.py`, 4D, SU(4); six of these levels rerun by the author). Not proved at all levels, and gg → hh and hhhh were not tested. So whether external gravitons exclude the four- and five-gluon mixture is open.

*What five gluons do say.* The graviton of Theorem 48, if massless, must reappear in the double trace Tr 12 Tr 345 at s_12 = 0, with residue A_3(1,2,h) A_4(h,3,4,5) and the same K. The residue is not zero, because A_4(h345) has a gluon pole.

**Gluons and gravitons together.** Let g be a gluon, h a graviton (or its multiplet) and Het_M the heterotic amplitudes with scale M and gluon coupling g². In them the gluon pole has strength g² in gggg, √K_M g in gggh, K_M in gghh, and the graviton pole K_M in all of gggg, gghh, hhhh, where K_M = g²/M. By the equivalence principle the same holds in any theory, with one K.

**Proposition 52.** (a) *Gluon-graviton scattering gives no bound.* The amplitudes gggg, gggh and gghh, with positivity in the coupled channels gg, gh, allow K as small as we like at fixed g² and m_1. (b) *With graviton-graviton scattering, mixtures die.* Let gggg, gggh, gghh, hhhh be sums of heterotic amplitudes with scales M_i and independent real weights in each of the four, where no ratio of two scales is rational. If all pole strengths are right and all coupled channels are positive, only one scale occurs, so K = g²/m_1.

*Proof.* (a) In member i rescale the graviton leg by 1/√K_i. Its residue matrices stay positive, and the strengths become g², g, 1 for the gluon poles of gggg, gggh, gghh, and 1 for the graviton pole of gghh. Mix all three with the same weights w_i, Σ w_i = 1. These strengths are unchanged and residues stay positive. Rescale the leg back by √K with K = Σ w_i K_i: all poles are right, and K → 0 as in Proposition 50. The graviton pole of gghh is in the channel gg → hh, whose positivity involves hhhh and is not asked for in (a).
(b) Units g² = 1. Let w, v, u, x be the weights in gggg, gggh, gghh, hhhh, where member i has strengths 1, √K_i, K_i, K_i. The poles say Σ w_i = 1, Σ v_i √K_i = √K and Σ w_i K_i = Σ u_i K_i = Σ x_i K_i = K. At each level the state of highest spin is unique and couples to gg, gh and hh. So the 2×2 determinants of a single string vanish there, and with weights they give v_i² ≤ w_i u_i (adjoint channel) and u_i² ≤ w_i x_i (singlet channel), with w_i, x_i ≥ 0. Hence w_i + x_i − 2u_i ≥ 0. Its sum against K_i is zero, so u_i = w_i = x_i. Then v_i ≤ w_i, and Σ w_i (√K_i − √K)² = 2K − 2√K Σ w_i √K_i ≤ 2K − 2√K Σ v_i √K_i = 0. So K_i = K whenever w_i ≠ 0. ∎

*What this means.* The guess K ≥ g²/m_1 survives every mixture once gravitons scatter off gravitons, and fails without that. This is not a bound for all amplitudes: deformations that are not sums of strings go below it even in the full system (`gravsdp.py`, below). In (a) no claim is made about five gluons.

**Checks (`ghscat.py`).** SU(4), four dimensions, levels 1 to 8, adjoint channel gg, gh: the determinant of the heterotic residues vanishes at the highest spin with one constant (8.0000000000) for all eight levels, and is positive at the other spins. The sum rule K/(−t) = Σ_m (2m + t) r_m(t) for gh → gh, r_m the stripped residues, holds to six digits at two values of t. The uniqueness of the top state in the singlet channel is by oscillator counting, checked numerically at levels 1 to 8 by `gravsdp.py check`. The algebra of (b) is in Lean (`one_string`).

**The full four-particle system (`gravsdp.py`).** The guess K ≥ g²/m_1 also fails for gggg, gggh, gghh and hhhh together. This is a numerical result with certificates, in four dimensions with SU(4); positivity at all levels is not proved.

*Set-up.* Units g² = m_1 = 1, graviton leg rescaled by 1/√K. Every amplitude is the Virasoro-Shapiro factor times a rational function times its spinor factor. The heterotic values, derived from the worldsheet correlators, are, with d = (1+s)(1+t)(1+u) and all momenta incoming (h^± is the helicity of the non-supersymmetric half):

| amplitude | rational function |
|---|---|
| gggg, one trace; two traces | −1/(st); −K/(s(1+s)) |
| gggh | 1/(stu) |
| gghh, +−; ++ | 1/(stu); λ/(s(1+s)) |
| hhhh, ++−− | X (1 − s² + 2stu − t²u²)/(stu·d) |
| hhhh, +++−; ++++ | X/(stu); X (2 − stu)/d |

The string has λ = 1 and X = 1/K = 1. The graviton pole of hhhh has strength X, so a theory needs XK = 1. The coupling λ of two equal-helicity gravitons to the massless scalar is free; factorisation makes the massless poles of ++−− and +++− proportional to λ²X and λX. Each function is deformed by sums of products of 1/(x+a), a ≤ P, with no new massless pole and, at fixed t, no faster growth than the string's. Conditions: positive residue matrices for gg and gh± in the adjoint (2×2), for gg, hh(++), hh(+−) in the singlet (3×3), and in all other channels.

*The string passes.* All 412 matrices at levels 1 to 8 are positive. At the highest spin of each level the singlet 3×3 matrix has rank one, which confirms numerically the input of Proposition 52(b) that was only counted before. One relative sign between helicity amplitudes was fixed by this test, not derived.

*Certificates.* Rational coefficients at P = 2 (λ = 0 for A and D; λ = 1 for C), checked by a second evaluation with 80 digits:

| file | K | X | levels checked | least eigenvalue at unit diagonal |
|---|---|---|---|---|
| `gravsdp_A.json` | 1 | 1/2 | 1 to 25, 30, 40, 60, 80 | 0.062 (level 2); 0.43 at level 80 |
| `gravsdp_D.json` | 5/6 | 6/5 | the same | 0.049 (level 2); 0.34 at level 80 |
| `gravsdp_C.json` | 9/10 | 10/9 | 1 to 12 | 0 within rounding: on the boundary |

At unit diagonal the margin of D grows with the level from 12 on; that of A falls slowly from 0.44 to 0.43. D is a direct counterexample to the guess, with all its matrices strictly positive and with the single-trace gluon residue at the first massive level held at the string's value (up to rounding below 1 part in 1000). C changes even less: there λ = 1, the one-trace gluon amplitude, gggh and gghh are exactly the string's, and hhhh is the string's divided by K. Only the two-trace function changes, from K/(s(1+s)) by (1−K) times

(3/4)/(s+2) − (3/4)/(s+2)·[1/(t+1) + 1/(u+1)] − (6/5)/(s+1)·[1/(t+2) + 1/(u+2)] − (5/4)/((t+1)(u+1)) + (9/5)/((t+2)(u+2)).

C obeys the softness of Theorem 48 but its d falls like 1/s at fixed t, slower than the string's 1/s². With these coefficients K = 0.8 fails at levels 2 and 3. In four dimensions the least K for gluons alone at P = 2 is 0.705 with levels 1 to 8 imposed and 0.716 with levels 1 to 16; at 8 levels gluon-graviton scattering does not raise it.

*Three errors corrected (28 December 2026).* (i) A factor 1/(t + k) with k ≥ 2 leaves a pole at u = k − m in the residue at every level m < k, that is, infinitely many spins there, unless these poles cancel. The first versions of A and B and of the table below had such leftovers, and the check stopped at spin 2m + 3 and missed them. The cancellation is now imposed exactly (`finite_spin`), and `verify` tests it. C already satisfied it. (ii) The entry gg, gh of the adjoint matrix was too small by √2, from the two graviton helicities; the referee's scripts pointed to it. With the factor restored, the string's 2×2 determinant at the highest spin vanishes at levels 1 to 5, as it must for a unique top state. (iii) The referee found that the family for d contained terms that do not fall at fixed t. The earlier A, B and D had d → constant ≠ 0 at t = 0, against assumption 4 of Theorem 48 and against the growth claimed above. The string's fall-off d = O(1/s²) is now imposed exactly (`growth`, `finite_spin`). This weakened the numbers: the earlier K = 3/4 and 4/5 are withdrawn. With K = 4/5 and X = 5/4 the search still finds points positive at the levels imposed (up to 25), but they fail at higher ones, so that value is not established. A and D are new, and K < g²/m_1 stands.

**Proposition 53 (if A is positive at every level, the full four-particle system gives no bound).** Let A be amplitudes with K = 1, λ = 0 and X = X' ≤ 1/2, positive at every massive level. Then for every ε > 0 there are gggg, gggh, gghh, hhhh with all pole strengths right, positive at every massive level, lowest massive level m_1 and K < ε g²/m_1.

*Proof.* Let A_M be A with scale M > 1; with the rescaled graviton leg it has strengths K = 1/M and X = X'M, and the others unchanged. Take w A + (1−w) A_M with w = 1/(2M). Then K = w + (1−w)/M < 3/(2M), and the mixture has X_mix = X'(w + (1−w)M). So K X_mix = X'[w² + (1−w)² + w(1−w)(M + 1/M)] ≤ X'[1 + (1 + 1/M²)/2] ≤ 2X' ≤ 1. Add to hhhh the type II amplitude with one scale ≥ 1, λ = 0 and strength 1/K − X_mix ≥ 0; it is positive by itself and exchanges states that do not couple to gluons. Now X = 1/K. All poles proportional to λ vanish on both sides. ∎

*What this means.* A alone is not a theory, since XK < 1 violates positivity on the graviton pole; the sum repairs that. Proposition 52(b) is not contradicted: it needs hhhh to be a sum of heterotic amplitudes, where X_i K_i = 1. As in Proposition 50, K → 0 only while the coupling to the level m_1 goes to zero (w → 0). The guess that measures the coupling to the first massive level instead is the subject of Proposition 54. Five and more particles, where factorisation is a much stronger condition, are open.

*Gluons alone, without mixing.* Mixing is not the only way below the guess. `gravmin.py` minimises K by linear programming over deformations of G and d that keep the string's own levels (SU(4), D = 10; P is the number of poles allowed in the deformation):

| | P = 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| least K at g² = 1 | 1.000 | 1.000 | 0.979 | 0.884 | 0.854 |
| least K at γ = 1 (heterotic: 0.416) | | | 0.394 | 0.354 | 0.334 |
| least K at σ_1 = 1 | 1.000 | 1.000 | 0.934 | 0.839 | 0.791 |
| the same, photon exchange allowed | 1.000 | 1.000 | 0.911 | 0.726 | 0.655 |

These are numbers, not proofs: levels 1 to 10 or more are imposed, 1 to 13 at P = 4, with d = O(1/s²) at fixed t as for the string. The last two rows belong to Proposition 54. The P = 3 and 4 optima stay positive, within rounding, at levels 1 to 25, 30 and 40, and the values with photon exchange are the same for bounds 10⁴ and 10⁶ on the coefficients (the photon term runs to the bound, so these are infima). If only the softness of Theorem 48 is asked (d → 0 at t = 0; option `soft`), the last two rows fall to 0.780 and 0.661 at P = 3, and the last to 0.489 at P = 4. The second row tries a repaired guess, K ≥ c γ m_1² with γ the coefficient of stu in G (2ζ(3) g² for the string). Mixing cannot beat it, since 1/M³ ≤ 1/(m_1² M). But the minimum keeps falling as P grows, so whether some c > 0 works is open.

**The refined guess.** Theorem 48 needs massive states in the single traces, so compare K with the coupling to the first of them. Let σ_1 be the spin-0 part of the residue of G/(tu) at s = m_1, up to sign, with σ_1 = g² for the string at m_1 = 1. The guess is K ≥ c σ_1 with some c > 0. It holds for every mixture of heterotic amplitudes, with c = 1, since w_i K_i sums to at least w_1 K_1. And softness does not relate g² to anything: −g²/(st) can be added freely.

**Proposition 54.** (a) *Without finite spin the guess and Theorem 48 both fail.* In units m_1 = 1, for any c > 0,

    G = g² + c·stu/((1−s)(1−t)(1−u)),   d(t|s,u) = 2c/(1−t) · [1/(1−s) + 1/(1−u)]

satisfies assumptions 1, 3 and 4 of Theorem 48 and positivity in every colour channel, with infinitely many spins at one mass, σ_1 > 0 and K = 0. (b) *So no positive sum rule proves the guess.* Suppose a linear combination of dispersion relations at fixed t ≤ 0, whose sums over states converge for (a), gives K − c'σ_1 = Σ (positive norms) × (weights ≥ 0) with c' > 0. This is impossible. (c) *Finite spin, numerically.* With finitely many spins at every mass, c = 1 is false: K = 0.655 σ_1 occurs for gluons alone (D = 10, SU(4); levels 1 to 13 imposed, positive in double precision at levels 1 to 25, 30 and 40), and K = 5/6 σ_1 in the full four-particle system (certificate D).

*Proof of (a) and (b).* Up to sign, G/(tu) has the residue cW at s = 1, with W = 1/((1−t)(1−u)) and u = −1−t, where 3W = 1/(1−t) + 1/(1−u). At fixed t both a and d fall like 1/s, and d has no pole at t = 0, so K = 0. Colour: at s = 1 every residue is a combination α/(1−t) + β/(1−u): with W as above, −uW = [2/(1−t) − 1/(1−u)]/3, −tW = [−1/(1−t) + 2/(1−u)]/3, and the double traces give 2/(1−t), 2/(1−u) and their sum. All partial waves p_l of 1/(1−t) are positive (it is 2/(3−x)) and those of 1/(1−u) are (−1)^l p_l. So positivity at every spin and in every D is one number per channel, α + β for even and α − β for odd exchange parity. These are positive in all channels of SU(4), SU(5) and SU(6), the least being 8/3 (`tower.py`); the referee reports all N ≥ 4. For (b), evaluate the identity on (a): the left side is −c'σ_1 < 0, the right side is a convergent sum of terms ≥ 0. ∎

*What this means.* The tower's couplings fall like (3 + √8)^−J, so low-energy data hardly see whether it stops at a finite spin. A linear program over all spectra with crossing at up to 34 points gave K = 0, as (b) leads one to expect. A bound for all amplitudes, if there is one, must use finite spin at each mass directly, for example through the shape of the leading Regge trajectory, not by positivity of sum rules alone. Whether some c > 0 survives finite spin is **open**: the minimum in the table keeps falling as P grows. The last row adds a multiple ≥ 0 of the open-superstring four-photon amplitude to all three double traces; it is positive, soft and has no graviton. At P = 5 it gives 0.493 (0.754 without photon exchange), the same with levels 1 to 10 and 1 to 13 imposed; higher levels were not checked. With level 1 of the single traces restricted to J = 0 and everything else at m ≥ 2, the infinite tower of (a) is excluded, so (b) no longer applies. A linear program over all spectra still allowed K = 0 with up to 73 crossing conditions. That is inconclusive, because larger runs hit the time limit. We could not build finite-spin amplitudes that approach (a): crowding the levels just above the first (spacing 1/2 or 1/3, small P) gave no solution, which is inconclusive for such small families.

*New or not.* Amplitudes with infinitely many spins at one mass are well known as extremal points of dispersive bounds (arXiv:2310.10729, arXiv:2607.27300), and are usually discarded as unphysical. The example (a), with field-theory relations and double traces, was found by the referee of Theorem 48 with g² = c = 1. We did not find (b) or (c) stated; the search was short, from abstracts and summaries. arXiv:2606.09980 reports that colour positivity blocks a direct normalisation by g² or Newton's constant and suggests a coupled gluon-graviton study, which `gravsdp.py` is a small version of.

**Finite spin used directly: a bound on spins.** The strength of gravity resists a bound, but its spins do not. Write G/(tu) = c_k(t)/(m_k − s) + … at a massive pole of the single traces, and let J_k be the degree of the polynomial c_k (even, since c_k is symmetric in t ↔ u). The states there have spin up to 3 + J_k. A pole of d(t|s,u) at t = μ whose residue has degree n in s is a colour singlet of spin up to 2 + n.

**Lemma (Martin's argument for these kernels).** Let D(t) = Σ_m R_m(t) (m + t/2)^(−a), a ≥ 1 an integer, where each R_m is a positive finite sum of Gegenbauer polynomials in 1 + 2t/m and m runs over a discrete set of positive numbers (so bounded away from 0). Suppose the sum converges for t ≤ 0 near 0, and D continues to a function regular on 0 ≤ t < t*. Then the sum converges on 0 ≤ t < t*, and also for complex |t| < t* with R_m(t) replaced by its bound R_m(|t|), away from the finitely many points t = −2m.

*Proof.* (i) All t-derivatives of R_m at 0 are ≥ 0, and |R_m^(j)(t)| ≤ R_m^(j)(0) for −m ≤ t ≤ 0. Induction: suppose Σ R_m^(j)(0) m^(−a) < ∞ for j < n. In the difference quotient at 0 of the (n − 1)-th derivative of the sum, the terms with fewer than n − 1 derivatives on R_m are dominated by these sums, and so is the change of the kernel in the last term. The rest is Σ m^(−a) [R_m^(n−1)(0) − R_m^(n−1)(−h)]/h, with terms ≥ 0, and it stays bounded as h → 0 because D is regular at 0. By Fatou Σ R_m^(n)(0) m^(−a) < ∞. So D can be differentiated term by term at 0. (ii) Take M > t* (M ≥ m_1 as well), remove the finitely many levels m ≤ M, and multiply by (1 − t/M)^(−a). Since −log(1 + t/2m) − log(1 − t/M) = Σ_k [(1/M)^k + (−1/2m)^k] t^k/k has coefficients ≥ 0 for m > M, each term R_m(t) (m + t/2)^(−a) (1 − t/M)^(−a) has Taylor coefficients ≥ 0 at 0. The function is regular on [0, t*), so by Pringsheim's theorem its Taylor series converges for |t| < t*, and the terms may be summed in any order. ∎

This is the repair, asked for by the referee, of step 4 of Theorem 48 (there a = 1): the factors (m + t/2)^(−a) have derivatives of alternating sign, so positivity cannot be used on them directly, and they are singular at t = −2m, inside the disk.

**Theorem 55 (every massive gluon resonance needs a lighter colour singlet).** Take the assumptions of Theorem 48, and also softness at t = 0 after the massless pole is removed: t_8F⁴ (d + K/t) = o(s⁴), on the same large contours in complex s. If the single traces have a pole at mass squared m_k of degree J_k, then two gluons exchange a colour singlet of spin at least J_k + 2 at a mass squared **strictly below** m_k.

*Corollary (the first massive level is fixed).* If there is a mass gap, so that no massive state is lighter than the first pole m_1 of the single traces, then J_1 = 0: G has residue σ_1·tu at s = m_1, with one free number, as in the heterotic string. No state exchanged there in the single traces has spin above 3.

*Proof.* Let ν = (s − u)/2. We may take m_k to be the lowest pole of the single traces whose degree is at least J_k: a singlet below it is also below the original one. So lower single-trace poles have degree below J = J_k.
1. For t < 0, d = Σ_m R_m(t) · 2(m + t/2)/((m + t/2)² − ν²), with R_m as in step 3 of Theorem 48. The coefficient of ν^J is d_J(t) = Σ_m 2R_m(t) (m + t/2)^(−1−J).
2. In the same way H = G/(su) has the ν^J coefficient H_J(t) = (massless part) + Σ_m (t/m) c_m(t) · 2(m + t/2)^(−1−J), and |c_m(t)| ≤ R_m(|t|).
3. Suppose no pole of d(t|s,u) in t of degree ≥ J in ν lies below m_k (step 7 turns this into a statement on singlets). Then d_J is regular for 0 < t < m_k: a pole of d there has a residue of degree below J in ν. It is regular at t = 0 too: for J ≥ 2 the graviton residue K does not depend on ν, and for J = 0 a massless pole of d counts as a pole of degree 0 and is excluded by the supposition. The sum converges at t = 0 by the added assumption (for J = 0 by assumption 4).
4. By the Lemma with a = J + 1 and t* = m_k, the sum d_J converges for 0 ≤ t < m_k. A pole of d at t = m_k is simple, so the levels above a fixed M_0 > m_k sum to O(1/(m_k − t)).
5. For complex |t| < m_k the terms of H_J above M_0 are at most (|t|/m) R_m(|t|) times a bounded multiple of (m + |t|/2)^(−1−J). So the sum converges there and equals the continuation of H_J, up to the poles of finitely many levels at t = −2m. The massless part of H is a multiple of 1/(su), regular for t > 0. Each c_m is a polynomial, so finitely many levels give no pole at t = m_k, and the levels above M give at most (m_k/M) · O(1/(m_k − t)) with a constant that does not depend on M. So H_J has no pole at t = m_k.
6. But G is symmetric, so H has a pole at t = m_k with residue c_k up to a constant, a polynomial of degree J in ν. Its ν^J coefficient is not zero. Contradiction. So d has a pole of degree ≥ J below m_k.
7. It is a colour singlet of that spin. Let μ be the lowest such pole and n ≥ J its degree, which is even. If μ = 0, then J = 0 by assumption 3 and it is the graviton. If μ > 0, d_n is regular on [0, μ), so by the Lemma d_n ≥ 0 there, and the leading coefficient of the residue is positive. The singlet in the t-channel is (dim G) times this residue, plus those of d(s|t,u) and d(u|s,t), plus a multiple of the single-trace residue. In the partial wave n the first is positive, the second and third together are ≥ 0 by steps 2 and 3 of Theorem 48, and the last is zero because its degree is below J. So a singlet of spin n + 2 ≥ J + 2 is exchanged at μ < m_k.
For the corollary, a singlet below m_1 is massless and has spin at most 2, so J_1 + 2 ≤ 2. ∎

*The string saturates it at every level.* Heterotic: at level k, J_k = 2k − 2, so the theorem asks for a singlet of spin ≥ 2k below level k. The highest singlet spin at level k − 1 is exactly 2k. `ladder.py` shows the sums H_J of step 5 diverging like 1/(k − t) at levels 1, 2, 3. The infinite tower of Proposition 54(a) shows again that finite spin is needed.

*A test that could have failed (`gravmin.py spin4`).* In the family of deformed heterotic amplitudes used above, fix the spin-5 part of the gluon resonance at level 2 (the t² coefficient of the residue of G/(tu)) to the string's value and make the spin-4 singlet at level 1 as weak as possible. Imposing colour positivity at finitely many levels gives, in units of the string's value:

| Family size P | levels imposed | least spin-4 singlet |
|---|---|---|
| 2 | 12 | 0.963 |
| 3 | 12 | 0.798 |
| 4 | 13 | 0.750 |

It never reaches zero, as the theorem says, but it falls as the family grows, so these numbers are not a bound on its strength.

*In words.* A resonance of the gluons with spin 3 + J forces a gravity-side particle of spin at least 2 + J that is lighter. Theorem 48 is the case where that particle is the graviton. So gluons with massive states and field-theory relations force the whole leading tower of the closed string, as far as the gluons' own spins go: if those grow without limit, so do the singlet spins, always one step ahead.

*New or not.* The method is standard. Ordering of spins by mass from positivity ("sequential spin constraints") is in arXiv:2410.01914 and arXiv:2412.17902. Section 4.1 of the second applies it to one colour-ordered super-gluon amplitude: the top spin grows by at most one per level. It has no double traces. arXiv:2606.09980 has the colour channels of the next theorem for SO(N) (its equation 3.8), and notes that without double traces the trace 1324 function cannot have s-poles. It does not assume BCJ relations and has no statement on spins of singlets against gluon resonances in the parts read (sections 1 to 3.2). arXiv:2411.04857 goes the other way: given a graviton, it shows which representations the heavy states of coloured scalars must include. It has no ordering of masses and no BCJ relations. The comparison with the step from J + 3 to J + 2 was not found in a short search. The proof is by hand.

**Theorem 56 (every gauge group except SU(2)).** Theorems 48 and 55 hold for every simple gauge group of rank ≥ 2, if the amplitude is

    f = c_1234 · G/(st) + c_1324 · G/(tu) + δ_14 δ_23 d(t|s,u) + (two more δδ),    c_1234 = f^{12x} f^{x34}, c_1324 = f^{13x} f^{x24}.

For G2, F4, E6, E7 and E8 the colour part of assumption 1 (the KK relations) holds automatically, and only the BCJ relations are assumed.

*Proof.* Only steps 2 and 3 of Theorem 48 use the group. They are replaced by |c_m,l| ≤ C R_m,l with R_m,l ≥ 0, where C depends only on the group. Later steps use only that the gluon sum is smaller than the singlet sum by a factor t/m, so any C will do.
1. In the s-channel c_1324 acts as −X on the symmetric and +X on the antisymmetric part of adjoint ⊗ adjoint, with X = T·T. On a representation ρ it is C_ρ/2 − C_A.
2. On the symmetric part c_1234 = 0. For ρ in it, not the singlet, unitarity for even l reads 2R_m,l + x_ρ c_m,l ≥ 0 in a normalisation of c. If x_ρ takes both signs, then |c_m,l| ≤ C R_m,l, and R_m,l ≥ 0 for even l.
3. It does take both signs. Let h, h' be orthogonal elements of the Cartan algebra and v = h⊗h' + h'⊗h. It has no singlet part. ⟨v|X|v⟩ = 0, because [h, h'] = 0. And Xv ≠ 0: take h not orthogonal to any root; if h' were orthogonal to all roots it would vanish. So the non-singlet part of v has average 0 but is not killed by X. Rank ≥ 2 is needed to have h' ≠ 0.
4. On the antisymmetric part outside the adjoint c_1234 = 0, and by the Jacobi identity X = 0 there. This part is not empty for dimension > 3. So R_m,l ≥ 0 for odd l.
5. For G2, F4, E6, E7, E8 adjoint ⊗ adjoint has exactly five irreducible parts, all different. So there are five invariant colour structures, and the two independent products ff and the three δδ are all of them. ∎

*Checks (`groups.py`).* Explicit structure constants for SU(3), SU(4), SO(5), SO(7), SO(8) and G2: X has both signs on the non-singlet symmetric part and is 0 on the antisymmetric part outside the adjoint. For SU(2) the only non-singlet symmetric part is the spin-2 one, and the theorems themselves are false, as the referee showed. For SU(2) the products ff are combinations of the δδ. So the SO(3) open superstring, with d = its δδ function minus G_VS/(tu), has the form above with G_VS the Virasoro-Shapiro function of the heterotic string, satisfies the assumptions, and has no graviton. For E8 the symmetric part is 1 + 3875 + 27000 with X/C_A = −1, −1/5, +1/30, from the known Casimirs. F4, E6, E7 were checked in the same way (dimensions, and tr X = C_A·dim/2).

*Why it matters.* The heterotic string's own groups are SO(32) and E8 × E8, and Theorem 48 covered only SU(N ≥ 4). By hand. The colour projections for SO(N) are in arXiv:2606.09980.

**Theorem 57 (one massive pole in the single traces forces unbounded spins, with a mass bound).** Take the assumptions of Theorem 55 (any simple gauge group of rank ≥ 2), with the softness at t = 0 sharpened to t_8F⁴ (d + K/t) = o(s^(2+δ)) for some δ < 1, on contours |s| = Λ_k with Λ_(k+1)/Λ_k bounded. (The heterotic string has s² log s, so any δ > 0.) Let the single traces have a massive pole, the lowest at mass squared m_1. Then
(a) there are infinitely many gluon resonances and their spins are not bounded: if J_m is the degree of c_m, then limsup J_m/(√m log m) ≥ (1 − δ)/(2√m_1);
(b) for every even n ≥ 2 two gluons exchange a colour singlet of spin at least n + 2 with mass squared at most m_1 ((n − δ)/(1 − δ))². If every δ > 0 is allowed, its mass is at most n·√m_1.

*Proof.* Let R_m(t) = Σ_l a_(m,l) P_l(1 + 2t/m), with P_l(1) = 1 and a ≥ 0, and S(j, t) = Σ_m R_m(t) m^(−1−j) for real j and t ≥ 0. S grows with t and falls with j.
1. *At t = 0: S(j, 0) < ∞ for j > δ.* f(ν) = (d + K/t) at t = 0 is even with poles at ±m, so ∮ ν f dν over |ν| = Λ_k gives Σ_(m<Λ_k) m R_m(0) = o(Λ_k^(2+δ)). The terms are ≥ 0. Thin the radii so that they grow at least by a factor 2 and at most by a fixed factor; the levels between two of them add o(Λ_k^(δ−j)) to S(j, 0).
2. *Near m_1: S(1, t) = ∞ for t > m_1.* Let J_1 be the degree of c at m_1. If S(1 + J_1, T) < ∞ with T > m_1, then the sum H_(J_1) of step 5 of Theorem 55, whose terms are at most a constant times t R_m(|t|) m^(−2−J_1), converges for |t| ≤ T up to the poles of finitely many levels at t = −2m. So G/(su) has no pole at t = m_1 with the power ν^(J_1). But by symmetry of G it has one. So S(1 + J_1, t) = ∞, and S(1, t) is not smaller, up to finitely many levels.
3. *Interpolation.* Write 1 + 2t/m = cosh θ, θ_m(t) = 2 arcsinh √(t/m). P_l(cosh θ) is a sum of cosh(kθ) with coefficients ≥ 0, so its logarithm is convex and even in θ. Hence P_l at θ_m(t) is at most (P_l at θ_m(T))^r for t < T and any r with θ_m(t)/θ_m(T) ≤ r ≤ 1. For m → ∞ the ratio tends to √(t/T), uniformly in l because it does not depend on l. So for every r > √(t/T) Hölder's inequality gives, with finitely many levels left out,

    S((1 − r) j_0 + r j_1, t) ≤ S(j_0, 0)^(1−r) S(j_1, T)^r.

4. *Growth.* Suppose S(n, T) < ∞ for some T > m_1 ((n − δ)/(1 − δ))². Then √(m_1/T) < (1 − δ)/(n − δ). Choose t slightly above m_1, j_0 slightly above δ and r slightly above √(t/T), so that (1 − r) j_0 + r n ≤ 1; this is possible because δ + √(m_1/T)(n − δ) < 1. Then S(1, t) < ∞, against step 2. So S(n, T) = ∞.
5. *A pole of d.* For even n ≥ 2 the sum d_n converges at t = 0. By the Lemma it would converge up to the first singularity of d_n, so d has a pole of degree ≥ n in ν at some t ≤ m_1 ((n − δ)/(1 − δ))². (Poles are discrete, so the end point is included.) Let μ be the lowest pole of d with degree ≥ n and n' its degree.
6. *It is a singlet.* As in step 7 of Theorem 55, its leading coefficient is positive and the other double traces add ≥ 0 to the partial wave n'. The single traces add nothing there: otherwise they would have a pole at μ of degree ≥ n' ≥ n, and by steps 1 to 6 of Theorem 55 d would have a pole of degree ≥ n below μ. This proves (b).
7. *Part (a).* Suppose J_m θ_m(t) ≤ κ log m for all large m, for some t > m_1 and κ < 1 − δ. Since P_l(cosh θ) ≤ e^(lθ), the bound on the terms in step 2 becomes t m^κ Σ_l |c_(m,l)| m^(−2−J_1), and |c_(m,l)| ≤ C a_(m,l). The sum is at most C t S(1 + J_1 − κ, 0) < ∞ by step 1, and G/(su) again has no pole at t = m_1. So J_m θ_m(t) > κ log m infinitely often, and θ_m(t) ≤ 2√(t/m). ∎

*In words.* One massive pole in the single traces with field-theory relations is enough to force particles of arbitrarily high spin, both among the gluons and among colourless particles, with an explicit ceiling on the masses of the latter: spin at least 4 below 2M_1, at least 6 below 4M_1, and so on, M_1 = √m_1 the mass of the lowest single-trace pole. (Coloured states seen only in double traces may be lighter; they do not count.) The ceiling is far from what the string does (spin 2k + 2 at mass √k M_1), so it is probably not optimal. It says "at least this spin", not every spin, and nothing about equal spacing or about the string being the only solution.

*Checks (`tower57.py`).* The inequality of step 3 on 3000 random spins, dimensions and masses; with √(t/T) in place of the exact ratio it fails at finite m, which is why large m is needed. The string's trajectory lies above the bound.

*New or not.* The ingredients are known. That one exchange of too high a spin forces infinitely many is standard (arXiv:1607.04253). For one planar amplitude arXiv:2612.07430 proves m_(J−1) < m_J ≤ 2m_(J−1) − m_(J−2) for the threshold masses, so at most linear growth of mass with spin; step 3 is a relative of that. Kaplan and Kundu (arXiv:2008.05477) argue from causality that with gravity present a single elementary particle of spin ≥ 3 outside the gravity sector needs higher-spin states of the gravity sector at or below its mass: the same message as Theorem 55. What we did not find is this obtained from four-gluon positivity and field-theory relations with gravity as an output, and the ceiling fixed by the lowest single-trace pole, which rests on the factor t/m (one unit of spin) between the gluon sum and the singlet sum. Short search; 2612.07430 read except its end, 2008.05477 only in part. By hand, author only, not refereed.

*Within current algebras gravity is quantised.* If the gluons come from a current algebra at level k, K = k g²/m_1. The state of n equal highest-charge gluons has norm proportional to k(k−1)…(k−n+1). If this is ≥ 0 for all n, k is a natural number, so K ≥ g²/m_1. This is the known unitarity condition for Kac-Moody algebras; it uses amplitudes with 2n gluons, and 1 < k < 2 is first excluded at six.

**Checked in Lean (`../lean/Forced.lean`)**: the colour inequality of step 2 and the no-pole estimate of step 5 of Theorem 48 (as statements about real numbers and series), the arithmetic of Proposition 50, the variance argument of Proposition 51(b), the algebra of Proposition 52(b), the integrality of k, and the last steps of Propositions 47 and 49. The physics that leads to these statements is not in Lean.

**Literature.** We found no bound of K by g² in this setting; the search was short. arXiv:2212.03871 bounds the rank of the gauge group from gauge-boson scattering with gravity, and arXiv:2606.09980 is the closest numerical work.

### Planar poles and integer levels from finite spin

Theorem 43 assumes that all poles sit in planar channels. Outside the field-theory case this follows from finite spin.

**Hypothesis (P).** A_n(ordering) is meromorphic, with simple poles at s_I = m for a discrete set of real m ≥ 0 and *any* subsets I, 2 ≤ |I| ≤ n − 2. At m = 0 the poles are planar, factorise on the gluon only, and A_3 is the Yang-Mills vertex. (A massless colour singlet contributes to products of traces, not to a single trace.) *Finite spin:* finitely many spins are exchanged at each m > 0. (Signs: here s_I = +m; M2, N2 and M4 use s_I = −m, so change the sign of all s_ij when they are applied.)

Finite spin is used in this form. On s_I = m boost the legs of I together with P_I fixed, momenta and states. The two sides then exchange states in a finite-dimensional representation of SO(D−1), so the residue is a Laurent polynomial in the boost parameter z.

**Theorem 58.** Let the A_n obey (R) with κ ≠ 0 (κ may be complex) and (P). Then every massive pole of A_n(ordering) sits in a channel whose legs are neighbours in that ordering, at a mass squared m with κm/π an integer.

*Proof.* The proof of Theorem 39 uses only the massless poles, so its relations hold: for every leg i and both signs, Σ_k e^{±iκΣ_k} A_n(i in slot k) = 0. Take the residue at s_I = m > 0; it obeys the same relations. Let J be the complement of I.
1. *The relations split.* Take i ∈ I. Under the boost p_i → z a_i q + ..., with q null and q·P_I = 0, so s_ij = c_ij z + b_ij + d_ij/z for j ∈ J with c_ij = 2a_i q·p_j, and s_ij is fixed for j ∈ I. The legs of J cut the cyclic order into arcs. Slots in one arc have the same z-dependence in Σ_k. Slots in different arcs have different coefficients of z: they differ by 2a_i q·p_T with T a run of consecutive legs of J, not all of J, and this is not 0 at generic points. (All of J gives 0, which closes the circle.) Exponentials e^{iκCz} with different C are linearly independent over the functions meromorphic at z = ∞, and the factors e^{iκd/z} and the residues are such functions. So the relation holds for each arc separately.
2. *One arc.* Fix everything except the order of the k legs in one arc between two legs of J, and let f be the residue as a function on the k! orders. Step 1 gives, for each leg i of the arc and each order of the others, Σ_slots e^{iκ Σ_(j before i) s_ij} f = 0. Let V(τ, σ) = ∏ e^{iκ s_ab} over the pairs {a, b} whose order differs in τ and σ. Then V f = 0: for given τ let i be its first leg, and sum over the slots of i in σ first; the pairs with i contribute exactly the weight above, and the others do not depend on the slot.
3. *Determinant.* V is Varchenko's matrix of the braid arrangement, and det V is a product of powers of 1 − e^{2iκ s_S} over the subsets S of the arc with |S| ≥ 2, s_S = Σ_(a<b in S) s_ab. For S ≠ I the invariant s_S is not constant on s_I = m (Lemma B for n ≥ 5; for n = 4 there is no such S). So at generic points det V ≠ 0 and f = 0, unless the arc contains all of I and e^{2iκm} = 1. ∎

*What it gives.* If κ is not real there are no massive poles at all. For real κ the masses squared are multiples of π/κ, for every n, without looking at four gluons first. Counting solutions, the residue has (|I|−2)! (|J|−2)! independent orderings, the number for two disk amplitudes.

*Why κ = 0 is different.* The coefficients are then 1 and Σ_k, polynomials in z, and nothing separates the arcs. The heterotic string uses this freedom.

*Finite spin is needed for this proof.* At four points sin(κu) X, sin(κt) X, sin(κs) X with a symmetric X that has a pole at any m satisfies the relations; its residues are then not polynomials.

**Theorem 59 (Theorem 43 without planar massive poles).** Let colour-ordered gluon trees in D = 10 be gauge invariant for all n and obey (R), (P) and reflection. Where all poles are planar let them obey the softness condition M4 with slope κ/π. Then one of three cases holds, the same for all n:
1. the single traces are those of Yang-Mills theory (double traces are not restricted);
2. the open superstring, α' = κ/π;
3. everything else: κ = 0 (the field-theory KK and BCJ relations), and some A_n has a massive pole in a non-planar channel.

In case 3 let the four-gluon amplitude itself have such a pole, and let it satisfy the assumptions of Theorem 57 (16 supercharges, simple gauge group of rank ≥ 2, positivity in every colour channel, softness of the double traces). If no massive state is lighter than the first single-trace pole, there is a massless graviton multiplet; without that condition a spin-2 colour singlet lies below the pole. In both cases the spins of the gluon resonances and of the colour singlets are unbounded.

*Proof.* If κ ≠ 0, all poles are planar by Theorem 58, so N2 holds and Theorem 43 applies: κ is real and the amplitudes are the string's. (Its four-point step for other κ needs A_4(1324) to have no pole at s = 0, which is in (P).) If κ = 0 and all poles are planar, Theorem 43 gives Yang-Mills. The rest is case 3, and Theorems 48, 56 and 57. ∎

*Exchange of assumptions, not a pure weakening.* Theorem 43 assumed planar poles and no spin bound. Theorem 59 assumes finite spin and planar *massless* poles.

*Limits.* (i) Case 3 is not solved for all n. It contains the heterotic string, but at four gluons also the deformed families of Propositions 50 to 54, and at five gluons the mixtures below. With 4D supersymmetry and an extra parity, six gluons do fix its four-gluon amplitude, up to two choices; that is published, see "Six gluons" below. (ii) If massive poles appear in single traces only from five gluons on, the gravity statement is not proved. (iii) (R) is still the strong assumption. (iv) The theorem rests on Theorems 35, 39 and 57; 35 and 57 are not refereed (attacked in `../independent/attack58/`, which found the n = 4 gap in 35, now repaired).

**Corollary 60 (five gluons do not force a single tower).** There are four- and five-gluon amplitudes that satisfy the assumptions of Theorem 57 and tree factorisation on all poles, gluon, graviton and massive, and whose massive levels are not the multiples of one unit. So no argument from four and five gluons alone, with these assumptions, can give the heterotic string's tower.

*Proof.* Take the mixture of Proposition 51(a) of two heterotic amplitudes with the same gluon coupling and level spacings M_1, M_2, M_1/M_2 irrational, weights w and 1 − w.
- *Linear conditions.* KK, BCJ, the Yang-Mills poles, positivity with finitely many spins, and the form of the graviton pole (K = Σ w_i K_i) hold for each member and pass to the mixture.
- *Softness.* The contours must avoid both sets of poles. The poles of both members in an interval of fixed length are bounded in number, so every such interval contains a radius at a fixed distance from all of them, and Λ_(k+1)/Λ_k is bounded.
- *Five gluons.* Give states of member i the coupling √w_i to two gluons, and its own couplings to a gluon and two massive states. A residue at one massive pole is then w_i times that of the member, also when the second pole is massive. The gluon and graviton poles are Proposition 51(a). ∎

*Gluons only.* The example is about gluon amplitudes. Whether external gravitons exclude it is open (Proposition 51, limits).

*At six gluons* the mixture fails, on the pole of one gluon in s_123 (Proposition 51(b)): one exchanged gluon allows a residue of rank one, and the mixture has rank two.

### Six gluons (published result, and what it adds here)

**Published (Huang, Wan, Wang, Zhou, arXiv:2612.39162, 24 December 2026; order by order already in Chiang, Huang, Weng, arXiv:2610.12318).** In 4D N = 4 Einstein-Yang-Mills theory, factorisation of six gauge scalars on one massless multiplet at s_123 = 0, with supersymmetry and a parity C, gives at p_3 = p_6 a closed equation Σ s_ij A_4(3,i,j,P) A_4(P,6,k,l) = 0 over the six splits, colour structure by colour structure. In our notation, with G = 1 at stu = 0, it says

    G = exp[F(s) + F(t) + F(u)], F odd;   double trace = −K G/(s(1 + βs)).

So any double trace needs a graviton pole. The field-theory relations come out; they are not assumed. With dispersion relations and positivity they find levels n·m_1, G the Virasoro-Shapiro function, and **two** solutions: β = 1/m_1 (heterotic) and β = 0 (as for asymmetric type II). We derived the equation and its solution before finding the paper; the credit is theirs. `sixgluon.py` confirms that both solutions satisfy the three colour projections to 1e-16, and that the mixture of Corollary 60 (2e-4) and other factors such as 1/(1 + s²) (2e-2) do not.

| | Theorems 57, 59 | arXiv:2612.39162 |
|---|---|---|
| Space, states | 10D gluons, 16 supercharges at four points | 4D N = 4, supersymmetry at six points |
| Field-theory relations | assumed (κ = 0) | derived |
| Extra parity C | not used | assumed; fails at one loop, and may fail in other tree expansions |
| Massless exchange at s_123 = 0 | not used | gluon and graviton multiplets only; extra Abelian vectors are left open |
| Growth of double trace | softness, intercept 2 | their contour condition, implied by the softness of Theorem 57 |
| Level spacing | not obtained | n·m_1 |
| External states for the bounds | gluons | gluons and gravitons; this is why their limit on the second solution is stronger |
| Conclusion for n ≥ 5 | none in case 3 | none; left open there too |

*So case 3, at four gluons and under the union of these assumptions, has two members.* It is not "the heterotic string only", and nothing is shown for five or more legs. For 10D gluons whose momenta lie in a 4D subspace, a violation of C is a ten-dimensional Levi-Civita term ε(p,p,p,p,e_1,...,e_6) in the six-gluon tree. So C reads "no such term". That is our reading.

**Proposition 61 (small additions).** Let G = g(s)g(t)g(u), g(x)g(−x) = 1, be meromorphic with simple poles only at s, t, u ∈ P, P a non-empty set of m > 0.
(a) *Finite spin alone.* If the residue of G/(tu) at every s = m ∈ P is a polynomial in t up to a factor without zeros, then P is λ·(ℕ minus finitely many numbers) for one unit λ, and P ∪ {0} is closed under addition. No positivity is used.
(b) *The second solution in ten dimensions.* Let β = 0 and G the Virasoro-Shapiro function. In D = 10, positivity of the four-gluon amplitude in the colour-singlet channel and in the channel of highest weight 2θ excludes every simple gauge group of rank ≥ 3. SU(3), SO(5) and G2 are not excluded by this. With external gravitons the published bound q ≤ 1 gives more in one line: dim ≤ 13, so G2 falls too, and only SU(2), SU(3) and SO(5) are left.

*Proof.* (a) g has poles exactly at P and zeros exactly at −P, all simple. At s = m the residue is g(t)/g(t + m) up to a constant and the factor 1/(tu); the zeros at t = 0 and u = 0 cancel that factor. The pole of g(t) at t = x ∈ P must be cancelled by a pole of g(t + m), so x + m ∈ P: P + P ⊂ P. The residue vanishes at t = y − m whenever y ∈ P and y − m ∉ P ∪ {0}, so there are finitely many such y. Going down from any y ∈ P in steps of m one ends at 0 or at one of these. So P lies in finitely many classes modulo m. These classes are closed under addition in the circle ℝ/mℤ, and a finite set closed under addition there is a subgroup. So P ⊂ λℤ for some λ. Take the largest such λ; a set of whole numbers closed under addition and without common divisor misses only finitely many. ∎
(b) Units m_1 = g² = 1, q = 1/K times the dual Coxeter number h. The singlet of spin 0 at level n needs 1 + 2q/n ≥ r_n dim(group), with r_n a ratio of two angular averages of the residue, computed exactly; the channel 2θ at level 1 needs q ≤ h/2. In D = 10, r_1 = 2/9. At n = 1 this is 1 + h ≥ (2/9) dim, which leaves SU(N ≤ 5), SO(N ≤ 9), Sp(6) and smaller, and no exceptional group but G2. Levels 2 and 3 exclude SU(5), SO(7), SO(8), SO(9), Sp(6) (n = 2) and SU(4) (n = 3) (`sixgluon.py`).
With gravitons: arXiv:2612.39162 lets the adjoint gluon pair mix with a gluon and a graviton and finds q ≤ 1 at β = 0, in D = 4. A ten-dimensional amplitude restricted to a 4D subspace obeys it, if their mixed amplitudes apply. Then 3 ≥ 1 + 2q ≥ (2/9) dim, so dim ≤ 13. ∎

*What this gives.* If the published condition holds for 10D gluons with momenta in a 4D subspace, then for SU(N ≥ 4) in D = 10 only the heterotic function is left at four gluons, and the guess K ≥ g²/m_1 holds. (In the published normalisation this is their bound q ≤ h on the heterotic branch. On the other branch gluons alone give q ≤ h/2, K ≥ 2g²/m_1, and gravitons q ≤ 1, K ≥ h·g²/m_1.) The reduction to 4D adds six Abelian vector multiplets, a case the paper leaves open. By colour they do not enter the equations used: three gluons couple to a singlet through a trace of three, so singlet exchange at s_123 = 0 gives only products of two such traces. So the counterexamples of Propositions 50 and 53 die at six gluons, if C and supersymmetry hold there. From string theory (b) is expected: type II has no gauge group in ten dimensions.

*Limits.* By hand, author only, not refereed. (a) fixes the levels, not G: a factor exp[c(sin(2πs/λ) + sin(2πt/λ) + sin(2πu/λ))] changes no residue and is excluded by growth, not by finite spin. (b) uses levels 1 to 3 only for the exclusions. The groups left were tested by the two channels above to level 16, and SU(3) with explicit colour matrices at K = 2, levels 1 to 4; that is not a proof that they are allowed. In arXiv:2612.39162 the introduction, the derivation, the classification, the bounds and the discussion were read, not all appendices.

**Finite spin as finite entanglement.** Cut an amplitude at s_I = m. The residue is a tensor with the legs of I on one side and the rest on the other, and finite spin with finite degeneracy says that its rank (Schmidt rank) is finite. In this language Theorem 58 reads: for κ ≠ 0 a finite rank is possible only across cuts into two intervals of the ordering. That is the structure of a matrix product state, an open chain of operators; here it is an output. This is a reading of the theorem and adds nothing to its proof.

**Checks (`planar.py`).** Varchenko's product for arcs of 2, 3, 4 legs. All solutions of the relations with residues of degree 1 in z (also 2 at n = 5), at n = 4, 5, 6 for two- and three-leg channels, m = 1, 2, 0.6, 1.5: none for non-integer m, and for integer m the predicted number, with non-planar entries below 10⁻¹³. The same code with the field-theory relations does find non-planar solutions at m = 0.6, as it should. A first version with complex momenta gave false solutions, because the phases were exponentially large; real momenta in signature (5,5) remove them. The general proof is by hand, author only.

**What is new and what is not.** That the zeros of the sines put the levels at integers is known at four points, with planar poles assumed (arXiv:2008.02293, its argument read in summary only; arXiv:2310.10710 states it as an expectation, seen in a search excerpt only). arXiv:2302.04895 finds at six points, in an effective-theory expansion, that the relations must be the string's or the field theory's. arXiv:2612.00152 and arXiv:2601.11705 assume planar channels (first two sections read, the rest in part). The determinant, with a separate weight for each hyperplane (here each pair), is Varchenko's; see arXiv:1711.01146 for Coxeter arrangements (not read in full). The proof needs only which factors occur; their powers were checked for up to 4 legs. We did not find planar poles derived from finite spin, or the three cases of Theorem 59; the search was short.

### m² = −1

There R_1 = (r + 2 cos θ)/(1+r): a massless vector with coupling² ∝ 1/(1+r) and a massless scalar with coupling² ∝ r/(1+r). H1 is
changed to allow these at level 1, and gauge invariance is added.

**Theorem 7.** For m² = −1, 0 ≤ r ≤ 1 and integer 3 ≤ D ≤ D_c(−1, r), there is a system of gauge-invariant colour-ordered amplitudes
for all n with H2-H4 and positive norms, whose φφφφ amplitude is exactly the family amplitude.

*Proof.* Build it as the planar tree amplitudes of a U(N) theory.
1. *Fields.* Adjoint φ (mass² −1), a gauge field A, an adjoint massless scalar S, and one adjoint massive spin-j field Φ_{n,j} (mass² n−1 > 0) for each
   c_{n,j} > 0 with n ≥ 2. Use Yang-Mills and, for each matter field, a free Lagrangian with D_μ for ∂_μ (Singh-Hagen
   type for Φ; its propagator has one pole, with the positive spin-j projector as residue, and a polynomial rest). Add Tr φ³, Tr Sφ², and
   Φ_{n,j}·J_{n,j} with J_{n,j} = i^j φ D^jφ + h.c. The on-shell cubic couplings are the g_{n,j}, and the gauge coupling is fixed by the spin-1
   part of R_1. All insertions of A keep the poles at the same masses.
2. *Infinitely many fields.* Φ_{n,j} enters quadratically plus J·Φ, so as an internal φφ–φφ line it contributes ½ J G_{n,j}[A] J, G the covariant
   propagator. Its part with k gluons is analytic when the sum of |momenta| is below about M_n/2. Expand in the scaling
   ∂ → λ∂, A → λA. Gauge transformations respect this grading, so each order is a gauge-invariant local term. Subtract orders ≤ L_n. By Cauchy's estimate L_n can be
   chosen so that for every k ≤ n the rest is below 2^{−n} when the sum of |momenta| is ≤ M_n/8. So the sum over n converges locally uniformly
   away from the poles for each k. An amplitude with finitely many legs has finitely many trees and finitely many such blobs.
3. *Four points.* The resulting φφφφ amplitude has the poles and residues of the target in both channels. The difference is an entire function E(s,t),
   real and symmetric. Add the quartic term with this form factor, writing monomials in p_1·p_2 and p_2·p_3 as contracted
   derivatives and replacing ∂ by D. A monomial of degree d gives at most C_k d^k terms with k gluons, and the coefficients of E fall faster than any
   geometric rate, so this converges for every k.
4. *Consistency.* Every partial sum is a local gauge-invariant Lagrangian with hermitian couplings, so its tree amplitudes
   factorise, are gauge invariant and have positive residues; the gluon residue is the sum over D−2 polarisations. These are closed
   conditions and survive the limit. ∎

As with Theorem 1, nothing is said about high energy. The amplitude A_5 of Theorem 6 does not help at m² = −1: its level-1 vector fails the
Ward identity (at r = 1, Y_14 = 1, Y_35 = 2 the two terms are 0.2309 and 0.2482, and they must be equal).

**Theorem 15 (five points with a high-energy condition).** Let m² = −1, r > 0, and D an integer, 3 ≤ D < D_c(−1, r). There is a five-point amplitude A_5 which, with A_4 the family amplitude, satisfies
1. exact factorisation at all levels, with positive norms and one state per (level, spin); level 1 is a massless vector with coupling² h = 1/(1+r) and a massless scalar S with coupling² r/(1+r);
2. gauge invariance of the amplitudes with external vectors it defines, A(Aφφφ) and A(AφX) for X = φ, A, S and every massive state;
3. |A_5| ≤ C_δ for Re Y_X ≥ δ, and A_5 = λ^{−Y_a}(β + o(1)), for Re Y_a < 1 not a pole, in the Regge limit of each channel.

*Proof.* Let K_n be the Koba-Nielsen (string) amplitudes at m² = −1, and Δ = A_4 − hK_4.
- *The vector drops out of Δ.* Its residues are ρ_m(Y) = (1−Y+r)_m/(1+r)_m − h(1−Y)_m/m!. So ρ_0 = 1−h = r/(1+r), and ρ_1 = [(1−Y+r) − (1−Y)]/(1+r) = r/(1+r): a constant, so only the scalar S. The whole vector
  exchange of A_4 is in hK_4.
- *The amplitude.* A_5 = hK_5 + C_5, where C_5 is the graph sum of Theorem 14 for Δ in place of A_4: the φ³ graphs p_a p_b carry the factor ρ_0, the kernels N_m are built from ρ_m, and
  E = Δ − (the four exchange terms). N_1 = ρ_1 is constant, so the factor 1/P², singular at level 1 where P² = 0, never appears; for m ≥ 2, P² = −(m−1) ≠ 0.
- *Level 0.* On Y_13 = 0 the residue is hK_4 + Δ = A_4 = A_3·A_4.
- *Level 1.* K_5 has the residue G[1 + (1−Y_24)/Y_14 + (1−Y_25)/Y_35] = 2G k·(p_3/Y_14 − p_5/Y_35), G = Γ(Y_14+1)Γ(Y_35+1)/Γ(Y_14+Y_35+1), k = (p_1−p_2)/2. Since 2P·p_3 = Y_14 and 2P·p_5 = Y_35, it is transverse. C_5 has the
  residue ρ_1[p_14 + p_35], which does not depend on Y_24, Y_25: a pure S exchange.
- *Levels m ≥ 2.* The residue is a polynomial of degree ≤ m in k. For r > 0 and D < D_c every c_{m,j}, j ≤ m, is > 0 (as in Proposition 4, with g = 2r > 0), so splitting it into traceless parts and dividing by g_{m,j} defines A(Φ_{m,j}φφφ). The
  double residues are symmetric because A_5 is one dihedrally symmetric function. The double residues with a vector come only from hK_5, so they are gauge invariant.
- *High energy.* K_5 has both properties (standard). C_5 has them by the proof of Theorem 14, which uses only that Δ is bounded and has the Regge limit of A_4 and K_4; positivity of ρ_m is not used. ∎

**Checks (`gauge5.py`, exact).** The transverse form of the level-1 residue; ρ_0 = ρ_1 = r/(1+r); with test functions for p, P, E: dihedral symmetry of C_5, level-0 residue Δ, and level-1 residue a scalar exchange, on all five
chords. The bounds rest on Theorem 14's estimates, by hand.

**Where this stops: six points.** A_6 = (constant)·K_6 + scalar and massive corrections cannot work. With g = √h the vector on chord 14 needs A(φφφA)² ∋ hK_6, while vectors on 13 and 15 need
A(φφA)²·A(AAφφ) ∋ h²K_6. So the correction must itself contain vector poles, and its dressed φ lines must emit vectors gauge invariantly while off shell. The dressing k(xY) of Theorem 14 does not: a separate
Ward identity ties the graphs with a φ line before and after the emission, and they carry different exponents Y_a, Y_a'. A gauge-covariant dressed propagator that keeps the bound and the Regge exponent would settle six points and probably
all n. Theorem 7 shows there is no obstruction without the high-energy condition; whether there is one with it is **open**. Theorem 20 below supplies the five-point amplitude with a vector, and Theorem 21 settles six points; seven or more remain open. Another warning sign: ρ_m has a negative leading-spin coefficient at every level checked
(2 to 7, r = 1), so A_4 is not the string plus a positive remainder.

**Theorem 16 (two vectors, two scalars).** m² = −1, r > 0, 3 ≤ D < D_c(−1, r), A_5 as in Theorem 15. There are gauge-invariant amplitudes A(AAφφ) and A(AφAφ), whose residues are the products demanded by A_4, A_5 and the vector's
coupling √h, positive in the Aφ channels, bounded for Re Y ≥ δ, and with weak Regge behaviour (along Y → +∞) in each channel.

*Proof.* Let s = Y_12, t = Y_23 (vectors 1, 2; scalars 3, 4), M_1 = ε_1·ε_2 p_1·p_2 − ε_1·p_2 ε_2·p_1 and M_2 = p_3F_1F_2p_3. Write A = aM_1 + bM_2.
1. *String.* K: a = 2Γ(s)Γ(t+1)/Γ(s+t+1), b = −4Γ(s+1)Γ(t)/Γ(s+t+2). So a, b = O(s^{−t−1}) at fixed t; a = O(t^{−s}), b = O(t^{−s−2}) at fixed s.
2. *What is demanded.* The vector pole at s = −1 and the φ pole at t = 0 have weight h, as in hK. The A_5 of Theorem 15 fixes the AφA coupling to its string-normalised value 1. So the φ pole at s = 0 and the vector pole at
   t = −1 have weight 1, not h. For m ≥ 2, A(Aφφφ) = √h K at t = −m gives A(AφΦ_{m,j}) after division by g_{m,j} > 0. Spin 0 is absent, by gauge invariance. The residue is
   Σ_j A(AφΦ_{m,j})² = α_m(s)M_1 + β_m(s)M_2, with polynomials of degree ≤ m−1.
3. *Solution.* A = hK + (1−h)·2p(s;t)M_1 + Σ_{m≥1} (lifts in the t-channel, as P in Theorem 14) of the residue differences α_m − hα_m^K, β_m − hβ_m^K. The structures M_1, M_2 are gauge invariant and polynomial, so
   any scalar lift is allowed. Degree ≤ m−1 gives O(s^{−t−1}); at fixed s the t-channel lifts are exponentially small. The residues at s = −m, m ≥ 2, are those of hK and define A(AAΦ_{m,j}) after division by g_{m,j}.
4. *A(AφAφ).* The same lifts in both channels, starting from hK. (Carried out in Theorem 20, step 5.) ∎

**Checks (`vector2.py`, exact).** The string decomposition, all five polarisation structures. At r = 0, D = 26 the demanded level-2 residue equals the string's: −2(s−1), −2s. For levels 2 to 5 at seven (r, D) the demanded
residues are combinations of M_1, M_2 with polynomial coefficients of degree ≤ m−1.

**A stronger condition was tested too.** If the Regge form also holds, on average, along the poles t → −∞ (the physical direction), positivity bites: forward, at s = −1, the b_m add with positive sign, and the vector exchange of weight h fixes the
average of m·b_m to 4h at high level. The states seen by φφ alone demand (numbers from `vector2.py`):

| r | D | allowed average | m = 2 | 4 | 16 | 32 | 64 | 100 |
|---|---|---|---|---|---|---|---|---|
| 1/100 | 10 | 3.96 | 4.02 | 2.84 | 1.62 | 1.31 | 1.09 | 0.99 |
| 1/2 | 10 | 2.67 | 5.00 | 4.41 | 3.32 | 2.77 | 2.31 | 2.07 |
| 1 | 10 | 2.00 | 6.00 | 6.40 | 5.10 | 3.70 | 2.80 | 2.41 |
| 1 | 40 | 2.00 | 6.00 | 7.40 | 21.4 | 16.5 | 6.60 | 4.37 |

The demand exceeds the average at low levels but falls. Only the limit m → ∞ is constrained.

**The high-level limit (`strict.py limit`).** At fixed D and r > 0,

    m·b_m (demanded, forward) ~ 8/log m → 0,   independent of r and D.

*Derivation.* At large m the residues have the Regge form in q² = 1+Y: φφφφ ~ m^{1−q²}Γ(1+r)/Γ(2+r−q²), Aφφφ ~ √(2h) (ε·q) m^{1−q²}/Γ(2−q²). In impact space b both are Gaussians of width² 2 log m, and the factor q becomes b/(2 log m).
The demanded strength is ∫|Aφφφ|²/φφφφ ~ (b/2 log m)², whose average is of order 1/log m. A factor 2 comes from parity: Aφφφ here is the string's, which has only spins with m−j even, at double strength, while the φφφφ couplings for
r > 0 are spread over all spins (up to m^{−2r}). For r = 0 both are doubled and the limit is 4/log m. The contribution of spins outside the Regge region was not bounded, so this is a **derivation, not a proof**.
*Check.* Exact against the large-m form at r = 1: 1.979 and 2.034 (D = 10, m = 200), 1.677 and 1.697 (m = 400), 1.621 and 1.635 (D = 5, m = 400).

So the forward cap 4/(1+r) is met from some level on (between m = 100 and 200 for r = 1, D = 10), and **this sum rule does not exclude any r > 0**. Away from the forward direction the leading Regge coefficients of a and b are functions
of Y_s fixed by the vector's charge only at the one point Y_s = −1, so no contradiction was found there either.

**Is there an amplitude with the strict property? Not found.** The search was over finite sums of satellites Γ(s+i)Γ(t+j)/Γ(s+t+l), which are Regge-behaved in every direction off the poles, with levels 0 and 1 and the spin bound imposed exactly
(`strict.py search`; positivity in A(Aφ → Aφ) for both parities by linear programming). The wave decomposition behind it gives the string positive at D = 10 and 26 and not at 27, levels 2 to 12 (`strict.py string`).
- With 32 satellites, r = 1, D = 10: a solution through level 4, none through level 6. With 110: one through level 6, none through level 10. At r = 1/100, 1/20, 1/10, 1/2 no solution was found through levels 14 to 16 with 32 or 64.
- Likely reason (power counting, heuristic): a term with i+j > 1 grows like m^{i+j−1} relative to the string in the backward direction, and positivity requires backward ≤ forward. Terms cancel this growth only in combinations that lower i+j,
  which leads back to the string's own term. So finite sums of this type probably fail for every r > 0. The LP margins are small (the smallest, −4·10⁻⁷ at r = 1/20, D = 4, is near solver tolerance), so this is evidence, not a proof.
- It concerns only this class. The family amplitude itself is not a finite satellite sum, and its backward growth is suppressed.

**Infinite sums (`tower.py`).** The family amplitude is a tower, Σ_k r/(r+k) Γ(s+k)Γ(t+k)/(k! Γ(s+t+k)), and the poles of its weights at k = −r soften the backward peak to m^{−2r}. The same was tried for a and b:
towers Σ_k c(k)/k! Γ(s+k+i)Γ(t+k+j)/Γ(s+t+k+l) with c(k) ∝ 1/(ρ+k)_q. A pair of towers with 2c_a(k) = c_b(k+1) − c_b(k) keeps the spin ≤ m, and ρ sets the backward power m^{i+j−1−2ρ}. Levels 0 and 1 are imposed exactly.
At D = 10, with 119 free coefficients, all inequalities hold at levels 2 to 12 for r = 1 and r = 1/10 (143 inequalities), but levels 13 to 15, not fitted, are violated. So this goes further than finite sums, but it is a fit level by level, **not an amplitude**.

**Theorem 17 (sum rules at fixed s give no bound).** m² = −1, D ≥ 4. If b falls faster than t^{−1−k} at fixed s, which is Regge behaviour for s > k−1, then

    Σ_{m≥1} b_m(s) = 4h/(s+1)   (s > −1),        Σ_{m≥1} m^k b_m(s) = 0   (k ≥ 1, s > k−1).

No finite combination of these rules, integrated against weights φ_k(s) for which the right-hand side converges, contradicts positivity in Aφ → Aφ, whatever strength is demanded from the vector or from Aφφφ. In particular they exclude no r.

*Proof.* A contradiction needs weights, not all zero, that are ≥ 0 on every allowed state at every level m ≥ 2. Put s+1 = q², n = D−2, j = β√m/2 and let m → ∞ at fixed β. The function b_m(s) of one state, normalised to 1 at s = −1, tends to
(1+κ z∂_z)Λ(z), z = βq, where Λ(z) = Γ(n/2+1)(2/z)^{n/2}J_{n/2}(z), with κ = 1/2 for natural and 1/(2(n−1)) for unnatural parity (n = 2: also 1/2). Rule k enters with m^k, so the highest k with φ_k ≠ 0 dominates. For it let K(β) = ∫φ_k Λ(βq).
Natural states give K + βK'/2 ≥ 0, so β²K is non-decreasing. It vanishes at β = 0, so K ≥ 0. On the other hand β²K = ∫(φ_k/q²) z²Λ(z) with ∫|φ_k|/q² finite: for k = 0 this is the convergence of 4h/(s+1), for k ≥ 1 the support has q² ≥ k.
The average of z²Λ(z) over β with a Gaussian of width R tends to 0 as R → ∞ at fixed q, and is bounded, so the average of β²K tends to 0. A non-negative, non-decreasing function with that property is 0. So K = 0, and φ_k = 0 by inversion of the Hankel transform. Descending in k, all weights vanish. ∎

*Checks (`sumrule.py`).* The state functions agree with the exact partial waves (error 10⁻¹⁶) and with the limit above at m = 10⁶ (error below 10⁻⁴, D = 4, 5, 10, 26). The string obeys the rules k = 0, 1 at s = 1/2.
A linear programme over 2407 states finds no non-zero test function at D = 5, 10, 26.
*Meaning.* The vector exchange makes 4h/(s+1) singular in the forward direction, and states at large impact parameter can absorb any demand. This is the usual infrared problem of a massless exchange. The theorem says that this route cannot give a no-go. It does **not** construct an amplitude.

The strict condition is therefore **undecided**: A(AAφφ) alone gives no contradiction by its fixed-s sum rules, and no example is known. The amplitudes of the proof of Theorem 16 do not have the strict property.

**The remaining big problem.** *At m² = −1, is the string (r = 0) the only member of the family that belongs to a complete tree-level theory: all numbers of particles, a massless gauge vector, positive norms and Regge behaviour?*
The natural next place to decide it was the coupled system φφφφ, AAφφ, AAAA. Theorem 18 shows that in D = 4 kinematics it does not decide it.

### Four vectors
*The question.* With φφφ = 1, Theorem 15 gives (Aφφ)² = h, and the pole weights of Theorem 16 then give (AAφ)² = 1 and (AAA)² = h = 1/(1+r). So in AAAA the exchange of φ is stronger than that of the vector by the factor **1+r** (string: 1).
An upper bound on this ratio would exclude part of the family.

*Set-up (D = 4 helicities; any theory in D ≥ 4 contains these amplitudes).* A(1⁻2⁻3⁺4⁺) = ⟨12⟩²[34]²F(S,T), A(1⁻2⁺3⁻4⁺) = ⟨13⟩²[24]²G(S,T), A(++++) ∝ S²H. Poles at S, T = N = m−1, spins ≤ m. In the S-channel F is elastic (P_j, positive);
G is elastic for −+ states (d^j_{2,2}, positive); F in the T-channel is the product of the −+ and +− couplings (d^j_{2,−2}), so its coefficients are bounded by those of G. Conditions used: (i) the sum rules Σ S^k Res_S = 0 at fixed T < −k, from Regge behaviour;
(ii) crossing: the sums over S-poles and over T-poles agree for S, T < −1.

**Theorem 18 (four vectors do not bound r in D = 4; one input numerical).** No finite combination of (i) and (ii), with weights for which the terms converge, contradicts positivity, for any value of (AAφ)², (AAA)² and the F³ coupling. Coupling AAAA to φφφφ and AAφφ does not change this:
a combination that is non-negative on all states has no AAAA part and no AA → φφ part acting on massive states.

*Proof.* Let ω be a combination that is ≥ 0 on every massive state.
1. *The sum rules drop out.* At high level and fixed impact parameter β the rule with the highest k dominates on the diagonal. For −− states (and for −+ states with G) it gives K(β) = ∫φ(q)J_0(βq)dq ≥ 0, T = −q². The vector exchange contributes 1/q², so ∫|φ|/q² is finite,
   and for k ≥ 1 the support has q² ≥ k. Then the averages of φ(q)/q near q = 0, which equal Gaussian averages of ∫K β dβ, tend to 0. As K ≥ 0, K = 0 and φ = 0. The off-diagonal entries (H and −+++) vanish by positivity of the matrix. Since (AAA)² appears only in the rule k = 0
   (in (ii) the vector pole 1/(ST) is the same on both sides), **ω does not see the vector's strength at all**.
2. *Crossing has a strictly positive solution.* Let A_b(σ,τ) = Σ_k (1+b−τ)_k/((1+b)_k(k+σ)) be the family amplitude, symmetric in σ, τ. The towers A_b(1−p−S, 1−T) are crossing symmetric in the sense of (ii), with S-poles (T+b)_{N−1+p}/(b+1)_{N−1+p}, N ≥ 1−p,
   and T-poles (S+b+p)_{N−1}/(b+1)_{N−1}, N ≥ 1. Take

       F_0 = [second divided difference in 1/(b+1) of the p = 2 towers, b = 3, 4, 5] − 60 [(b=4) − (b=3) of p = 1] + 80 (b = 2, p = 0),     G_0 = 200 (b = 2, p = 0),     H = A(−+++) = 0.

   The poles at S = −1 and S = 0 cancel, so there is no φ, no vector and no massless scalar. Every coefficient of F_0 (spins 0..m) and G_0 (spins 2..m) is strictly positive, and the T-channel coefficients of F_0 are at most 0.572 of those of G_0.
   So the matrix of every massive state is strictly positive. **This is checked exactly at levels N = 1..40 and at 60, 80, 120, not proved for all N.**
   Now ω(F_0, G_0) = 0 is a sum of non-negative terms with strictly positive matrices, so ω vanishes on every massive state.
3. *The known poles.* The string amplitude satisfies (ii), so ω vanishes on its φ and F³ terms together, and separately on its −+++ term. A combination of towers has φ exchange alone (−2 (b=1,p=2) + 3 (b=2,p=2) − (b=1,p=1) for F, with the same weights in the symmetric function H), so ω vanishes on φ and F³ separately.
   Hence ω of everything known is 0 for all couplings: no contradiction.
4. *Coupled system.* φφφφ is known, so on each massive state ω is a matrix [[α, β], [β, γ]] ≥ 0 on (AA, φφ). By steps 1 and 2, α = 0, so β = 0. What is left acts on Aφ → Aφ only, which is the problem of AAφφ alone (Theorems 16 and 17). ∎

*What this does not say.* It gives no amplitude: absence of a contradiction from finite combinations is weaker than existence. F_0 and G_0 violate the rule k = 0 and are not a theory; they only show that crossing does not constrain the strengths.
For step 4 it is assumed that the amplitudes of Theorem 16 satisfy the pole expansions of AAφφ in both channels; this was not rechecked.
In D > 4 the partial waves are stronger and step 2 is not done. Step 1 looks the same there: weights q^{−ν} are positive at large impact parameter only for ν ≥ D−4 (numerically, D = 5, 6, 8, 10, `flatvector.py`), and exactly at ν = D−4 the vector term diverges.
*Checks:* `fourvector.py` (positivity, cancelled poles, crossing), `flatvector.py`.

*Lesson.* The massless vector is an infrared shield: every sum-rule argument tried here loses the vector's coupling. A decision needs either D > 4 partial waves with crossing, or conditions beyond four points (one amplitude with all its factorisations), or an explicit construction.

### Vectors at five and six points

*The obstruction.* After Theorem 15 the six-point problem was reduced to one question: can a vector be emitted from dressed φ lines gauge invariantly, keeping the bound and the Regge exponents? The standard answer, the Low completion,
fixes the term of order k⁰ by gauge invariance. For a vector between legs n and 1 of A_n it contains the divided difference [A_n(p_1+k, …) − A_n(…, p_n+k)]/(…). These two terms carry the Regge exponents of different channels.
Take five points, legs A, 1, 2, 3, 4, with U = A_4(Y_34, Y_23) (vector absorbed into leg 1) and V = A_4(Y_12, Y_23) (absorbed into leg 4). In the Regge limit of channel 34, V gives λ^{−Y_12} on its own, which is larger than λ^{−Y_34} whenever Re Y_12 < Re Y_34.

**Lemma 19 (soft block).** Write A = ε·Σ_j c_j p_j and let P_b be a dressed φ propagator (Theorem 14, step 3) with e_b = Y_b P_b and g_b = 1/Y_b − P_b, both entire. At five points take

    c_1 = 2√h (P_A1 U + e_4A g_A1 V) − √h e_A1 e_4A D,   c_2 = −√h e_A1 e_4A D,   c_3 = +√h e_A1 e_4A D,   c_4 = −2√h (P_4A V + e_A1 g_4A U) + √h e_A1 e_4A D,

with D = (U − V)/(Y_34 − Y_12). Then
1. k·A = 0 identically, not only on shell;
2. the only poles next to the vector are those at Y_A1 = 0 and Y_4A = 0, with residues 2√h ε·p_1 U and −2√h ε·p_4 V, the products demanded (A(Aφφ) = 2√h ε·p, A_4 the family amplitude);
3. the other poles are those of U, V and D, at physical values of Y_12, Y_23, Y_34;
4. if A_4 has Regge behaviour λ^{−Y_a} in both channels, then in the Regge limit of each of the five channels, with the other variables fixed with real part in (0, 1), every coefficient c_j − c_3 is O(λ^{−Re Y_a}).

At six points (A + five φ) the same holds with D replaced by two divided differences, one for each invariant that changes when the vector moves from leg 1 to leg 5:
c_1 += −2√h e e D_x, c_2 += −2√h e e D_x, c_4 += 2√h e e D_y, c_5 += 2√h e e D_y.

*Proof.* 1 and 2 are algebra: Y_b P_b = e_b and Y_b g_b = 1 − e_b, and k·p_j are linear in the Y's. The pole terms give e_A1 e_4A (V − U), and the divided differences cancel it. 4, by channel.
- In the channels whose crossing chords include A1 (or 4A), that Y is large. So e and P of that chord are O((2/3)^λ), and g = O(1/λ).
- The surviving terms each carry U or V in their own Regge limit, or a dressed P, which gives λ^{−Y_b} with b the channel itself or a further decaying factor.
- The terms with the wrong exponent come with g = O(1/λ). For example g_A1 V = O(λ^{−1−Y_12}) in channel 12 is allowed because Re Y_a < 1 < 1 + Re Y_b.
The weights e_A1 e_4A make the divided differences act only where both poles next to the vector are near. ∎

*Checks (`softblock.py`).* 1 and 2 are exact (sympy, with U, V, P free). 4 is numerical, with A_4 = Γ(s)Γ(t)/Γ(s+t) at five points and with the φ³ graph sum of Theorem 14 as A_5 at six points, 40 and 12 random points per channel (fixed variables in (0.05, 0.95)), exponent read off between λ = 10⁴ and 10⁵.
The largest excess of the exponent over −Re Y_a is 0.000 in all 5 channels at five points and all 9 at six points (0 exactly in the channels next to the vector, where P carries λ^{−Y_a}). k·A is 4·10⁻³¹ of its terms.
The Low completion, gauge invariant as well, exceeds by up to 0.93 at five points and 0.91 at six points.

*What this settles, and what not.* It removes the obstruction named after Theorem 15: gauge invariance and Regge behaviour are compatible for a vector emitted from the external φ lines, at five and six points. It does **not** give the full amplitudes A(Aφφφφ) or A_6. Still needed after Lemma 19 ((a) and (c) are done in Theorem 20 below):
- (a) lifting the remaining residues (massive and vector poles in the channels away from the vector) with gauge invariance kept off the pole. A way that should work: write each residue as a function of the k·p_j and of the invariants that do not involve the pole variable, then dress the pole.
- (b) the same block for every pair of crossing channels that contain the vector, for example {A12} and {45A} at six points.
- (c) A(AφAφ) computed explicitly.
The block also gives β_a = 0 in the channels away from the vector, so the leading Regge terms there must come from (a).

### All poles of the five-point amplitude with a vector

**Theorem 20.** Let m² = −1, r > 0, 3 ≤ D < D_c(−1, r), and A_4, A_5, A(AAφφ) as in Theorems 15 and 16. There is an amplitude A(Aφφφφ) = ε·Σ c_j p_j with k·A = 0 identically and
1. poles only at Y_a = −m, m ≥ 0, in the five channels, with residues that factorise on the states already present, one per (level, spin): the residues in A1 and 4A, the level-0 residues in 12, 23, 34 and the vector parts at level 1
   are the products demanded by A_4, A_5, A(AAφφ) and A(AφAφ); the rest define gauge-invariant amplitudes A(Sφφ A), A(Φ_{m,j}φφA), A(SφAφ), A(Φ_{m,j}φAφ);
2. |c_j − c_3| ≤ C_δ for Re Y ≥ δ, and c_j − c_3 = O(λ^{−Re Y_a}) in the Regge limit of each channel, the other variables having real part in (0, 1).

*Proof.* Write A = h^{3/2}K + √h C, K the string amplitude. K has gauge invariance, the bound and Regge behaviour (standard). It carries the vectors, so C has only simple data (step 1).

*Step 1: data for C.* Double residues at (Y_a, Y_b) = (−m, −n), ρ_m the residue of Δ = A_4 − hK_4, K_v the string's A(Aφφφ).
- A1, level 0: 2ε·p_1 Δ(Y_34, Y_23). Levels m ≥ 1: Σ_j A(AφΦ_{m,j})A(Φ_{m,j}φφφ) minus the string part, fixed by A_5. The vertex is a tensor in F p_1 and p_1, and F p_1 is transverse to P, so every term is p_1 F p_a times a polynomial. 4A is the mirror image.
- 12, 23 and 34, level 0: (1−h)K_v. Level 1, vector part: A(AAφφ) − hK, and A(AφAφ) − hK (step 5).
- (12, 34): 2ε·(p_1+p_2) ρ_m(Y_23) at m = n, which is the charge of the exchanged state; K_v's residues if m or n is 0; zero for other m ≠ n (a choice).
Each is gauge invariant at its double pole, has degree ≤ the level in each exchanged relative momentum (ε included), and any such polynomial defines three-point couplings, because all g_{m,j} > 0.

*Step 2: lifting.* Let I_{a,m} = ∫dx χ x^{Y_a+m−1} k(P_m x·…) be the dressed pole of Theorem 14, damped in the chords crossing a and in the squares of the others. For residues R_{a,m} with matching double residues R_{am,bn} put

    F = Σ_{a,m} I_{a,m} R_{a,m} − Σ_{a,b compatible} Σ_{m,n} I_{a,m} I_{b,n} R_{am,bn}.

The residue of F at Y_a = −m is R_{a,m}: the residues of the other terms, I_{b,n}·Res_a R_{b,n} and −I_{b,n}R_{am,bn}, cancel. The P_m make the sums converge. Regge: a term with a chord crossing a is O((2/3)^λ); every other term contains I_{a,m},
or an R_{b,n} with b compatible with a, which has the four-point Regge behaviour in channel a. So each c_j − c_3 is O(λ^{−Re Y_a}).

*Step 3: the Ward defect is entire and small.* Let W = k·F = Σ c_j k·p_j. The k·p_j are linear in the Y's and each residue is gauge invariant on its pole, so W has no poles. In I_{a,m}R_{a,m} only the change of k·p_j from Y_a = −m to Y_a counts, which is a constant times (Y_a + m).
So W is O(λ^{−Re Y_a}) in every channel, not only O(λ^{1−Re Y_a}), and it is bounded for Re Y ≥ δ, since (Y_a+m)I_{a,m} is.
At Y_A1 = Y_4A = 0, Y_12 = Y_34 all k·p_j vanish, and W = −Δ + Δ = 0 there: only the poles of c_1 and c_4 contribute, and charge is conserved.

*Step 4: gauge repair.* Let s = Y_A1 + Y_4A, e(s) = s∫χ x^{s−1}dx, g(s) = (1 − e)/s, both entire, and d = Y_12 − Y_34. Then

    W = (Y_A1 + Y_4A) g(s) W + e(s) W,    e(s) W = e(s)·(Y_A1 b_1 + Y_4A b_4 + d b_d),

with b_d, b_4, b_1 the successive difference quotients of W in d (at fixed Y_12 + Y_34), Y_4A and Y_A1 down to the common zero. All are entire. Since k·p_1 = −Y_A1/2, k·p_4 = −Y_4A/2 and k·(p_1+p_2−p_3−p_4) = d,

    C = F + 2(gW + e b_1) ε·p_1 + 2(gW + e b_4) ε·p_4 − e b_d ε·(p_1 + p_2 − p_3 − p_4)

has k·C = 0 and the poles and residues of F. In channels A1, 4A, 12, 34 the variable s grows, so e is exponentially small and gW is O(λ^{−1−Re Y_a}). In channel 23 s is fixed, and W and its quotients are O(λ^{−Re Y_23}). The joint bound follows in the same way.

*Step 5: the four-point residues.* R_{12,m} and R_{23,m} are built by steps 2 to 4 one level down, with Y_a = −m fixed. All steps are then polynomial in the exchanged relative momentum q_a = k·k_a and k_a·p_4, and k_a enters W with the same degree as in the data, so the spin stays ≤ m.
For 23 the gate is again Y_A1 + Y_4A and the common zero is that of step 3. For 12 it is Y_4A − d with d = −m − Y_34, and the zero at Y_4A = d = q = 0 holds because the pole (12: m, 34: m) carries the same charge as φ. R_{A1,m} is given.
The vector part at 23 must also be gauge invariant in the exchanged vector. There use A(AφAφ) = hK + Σ (lifts of α_{m,j}M_1 + β_{m,j}M_2) in both channels: every single spin exchange is such a combination, with degree ≤ m−1, since
F_1p_4·F_2p_3 = M_2 − (t/2)M_1 and the second structure is −((s+1)/2)M_2 + (t(s+t+1)/4)M_1. This also supplies the computation missing in Theorem 16, step 4. ∎

**Checks.** `lift5.py` builds the whole amplitude for a system with levels 0, 1, 2 in all five channels at r = 1. The data in which a level is 0, or on the pair (12, 34), are those of the family; the (A1 or 4A: m ≥ 1, other: n ≥ 1) data are test polynomials within the spin bounds, not the demanded ones.
- `poles`: k·A is 7·10⁻³² of its terms; all 15 residues agree with the R_{a,m} to 4·10⁻¹¹; the R_{a,m} have the prescribed double residues to 7·10⁻¹², are gauge invariant to 2·10⁻³¹, and have no spin above the level to 2·10⁻³⁰. Without the repair k·A is 0.015 and 0.022 at the two points tried.
- `regge`: the worst exponent + Re Y_a, 4 to 8 random points per channel. Channels A1 and 4A: 0.000. Channels 12, 23, 34 at λ = 10⁶: 0.020, 0.014, 0.011, an excess that shrinks with λ: 0.002, 0.001, 0.000 at λ = 10¹⁴ (same points).
- `vector2.py`: the two identities of step 5, exact.
The estimates for infinitely many levels, the joint bound, and the demanded data for m, n ≥ 1 are **by hand only**. The dressing in the script is e^{−ξ}(1 + ξ + ξ²/2), flat enough for three levels, instead of k_N.

*Remarks.* Theorem 20 does not use Lemma 19, and replaces it at five points. The solution is far from unique: any gauge-invariant entire function with the same bounds can be added.

### Six scalars

Chords of the hexagon: six short (13, 24, 35, 46, 15, 26), each cutting φ² | φ⁴, and three long (14, 25, 36), each cutting φ³ | φ³. h = 1/(1+r) is the squared coupling of the massless vector,
r/(1+r) that of the massless scalar S, and g_{m,j}² > 0 those of the massive states Φ_{m,j}.

**Theorem 21 (six scalars).** Let m² = −1, r > 0, 3 ≤ D < D_c(−1, r), A_4 the family amplitude and A_5 as in Theorem 15. There is a six-scalar amplitude A_6 which with A_4 and A_5 satisfies
1. poles only at Y_a = −m, m ≥ 0, on the nine chords, and exact factorisation at every level on states already present, one per (level, spin), all of positive norm;
2. the level-1 vector couples through gauge-invariant amplitudes (A(Aφφφφ) of Theorem 20 on short chords, A(Aφφφ)² on long chords);
3. |A_6| ≤ C_δ for Re Y ≥ δ, and A_6 = O(λ^{−Re Y_a}) in the Regge limit of every channel, the other variables having real part in (0, 1).

So at m² = −1, r ≠ 0 (here r > 0) is **not** excluded at six points by factorisation, positivity, gauge invariance, the joint bound and weak Regge behaviour. This removes the obstruction recorded after Theorem 15
("Where this stops: six points").

*Proof.* Notation of Theorem 20, step 2: I_{a,m} is the dressed pole.

*Step 1: gluing.* Let R_T be residues on sets T of compatible chords with levels, such that the residue of R_T on a further chord b is R_{T+b}. Put

    A_6 = Σ_T (−1)^{|T|+1} (Π_{a∈T} I_{a,m_a}) R_T,

the sum over non-empty sets T of compatible chords and over levels, |T| ≤ 3. The residue at Y_a = −m is R_{a,m}: for T not containing a, the residue of the T term is Π I times R_{T+a}, which cancels the term T+a. Only T = {a} is left.
No gauge repair is needed, because all external legs are scalars.

*Step 2: data.*
- Long chord, level m: Σ_X A(φφφX) A(Xφφφ), X over φ, the vector A, S and Φ_{m,j}. It is fixed by A_4 and A_5. Each term is a square on reflected kinematics, so positive.
- Short chord: level 0 is A_5. Level 1: the vector through Theorem 20, S through A(Sφ⁴). Levels m ≥ 2: A(Φ_{m,j}φ⁴).
- A(Sφ⁴) and A(Φ_{m,j}φ⁴) are built by step 1 at five points. Their data: the long chords are given; the short-short pairs need the four-point functions A(XX′φφ) (chords 13 and 15, or 13 and 35) and A(XφX′φ) (chords 13 and 46).
- Those four-point functions: if X or X′ is φ, from A_5; if both are vectors, from Theorem 16 and Theorem 20, step 5; if one is a vector, from the residues of Theorem 20; otherwise they are built by step 1 at four points.
  Their poles in the channels (Xφ) are fixed by A_5. Poles in the channel (XX′) (the triangle 13, 35, 15) need A(XX′X″): with a φ, from A_5; with a vector, from Theorem 20 (charge at equal levels, plus the string part);
  otherwise it is set to zero (a choice, invariant under rotation and reflection).

*Step 3: agreement.* Every double and triple residue is a product of the same three- and four-point amplitudes whichever chord is cut first, because each four-point function was defined with exactly these residues.
The lifts are polynomial in the exchanged relative momentum with unchanged degree, so the spin stays ≤ the level, and g_{m,j} > 0 lets one divide.

*Step 4: high energy.* Take the Regge limit of channel a. A term with a chord crossing a is O((2/3)^λ). Any other T either contains a, and I_{a,m} gives λ^{−Y_a}, or is compatible with a, and then R_T has the lower-point Regge
behaviour in channel a. If |T| = 3, T contains a or crosses it. Powers of the crossing variables in R_T have weight ≤ m and are absorbed by the damping in I, as in Theorem 14, step 4. The same terms give the joint bound. ∎

*A finding on the way.* A(AAA) of the family is not pure Yang-Mills. The residue of A(AAφφ) at the vector pole contains the string's F³ term: 2(ε_1·k_2)(ε_2·k_3)(ε_3·k_1) added to the Yang-Mills vertex.
With it left out the cuts do not agree (mismatch 0.12 and 0.05).

*Normalisation.* In Theorem 20 an external vector carries an extra factor √2: 2√h ε·p there is √(2h) ε·p for a unit-norm vector.

**Checks.** `multiparticle/lift6.py`, r = 1, levels 0 and 1, with the family's actual data at these levels (φ, the vector, S), not test data.
- `low`: for φ⁵, Sφ⁴ and the vector with φ⁴, every residue on one chord has the prescribed residue on each further chord: worst mismatch 6·10⁻¹⁰.
- `six 02`, `six 03` (all sets containing chord 13 or chord 14 as first chord, all levels): one chord cut 1.6·10⁻⁹, two chords cut 6·10⁻¹⁰.
- `direct`: the residues of A_6 itself at levels 0 and 1 on chords 13 and 14 agree with the R_{a,m} to 6·10⁻¹⁰, and A_6 is unchanged by a rotation and by a reflection to 10⁻⁴⁰ (one random point).
- `regge`: worst exponent + Re Y_a, 3 random points each. Channel 14: −0.003 at λ = 10⁶. Channel 13: −0.002 at λ = 10⁶ and −0.001 at λ = 10⁹.

Levels m ≥ 2 at six points, convergence of the infinite sums and the joint bound are **by hand only**. The proof has had no outside or independent check. A_6 is far from unique.

**What is left: seven or more points.** A_7 needs A(AAφφφ) with gauge invariance in two vectors at once (chords 13 and 35). A_8 needs A(AAAA) (chords 13, 35, 57, 71). The gauge repair has only been done for one vector.
Whether r ≠ 0 is excluded for all n at m² = −1 is open.

## 5. Relation to prior work

| Source | What it has | Difference |
|---|---|---|
| arXiv:2302.12263 | the family; its double integral is a five-point Koba-Nielsen integral with one leg frozen; asks for higher points | no n-point result |
| arXiv:2409.09561 | says no n > 4 generalisation is known and asks for one | Theorem 1 gives one, without duality |
| arXiv:2312.07652 | sum rules at levels ≤ 1 through six points, one S and one V; every m² ≥ −1 passes; also excludes some string integrands multiplied by a form factor P_n(u) | level 2 is what excludes; Theorem 6 instead changes the u variables themselves and averages over w |
| arXiv:2603.04485 | m² = −1 fixed at levels ≤ 2 *assuming minimal degeneracy* (its six-point mismatches are eqs. 8-9) | Theorem 2 allows any degeneracy |
| arXiv:2609.28617 | any degeneracy, eight points, m² = 0 by the twisted test | Theorem 2: six points, one formula, m² = 0 included |
| arXiv:2505.05553 | bounds on form factors at m² = 0 in soft kinematics; the string saturates them | other kinematics, no conflict |
| arXiv:2609.29919 | massless N = 4 multiplet in D = 4: six-point supersymmetry, scalar parity, residue positivity and an exact unsubtracted forward dispersion relation leave only the Veneziano form | other external states; it assumes the kind of high-energy input Theorem 1 shows is needed here |
| arXiv:2610.01101 | residue pairing, a crossing-spin bound and a complex Regge bound leave only the string for n ≥ 5 | Theorem 24: for this family, pairing at five points and levels ≤ 2 is enough |
| arXiv:2511.16280 | worldsheet and n-point functions for Mandelstam's family; lists the hypergeometric amplitudes as future work | so target (B) is not available from it |

That the general-intercept Koba-Nielsen model has negative-norm states is old: a review chapter (doi 10.1007/978-3-031-23042-4_18, seen only
as a search extract) says so for generic intercept. What may be new in Theorem 2 is the uniform six-point formula for every m² > −1 and
D ≥ 3, not the existence of ghosts. The 1970s literature has not been searched.

Nothing at n ≥ 5 for r ≠ 0 was found in the local collection of papers (keyword search). The general idea that contact terms can repair
factorisation is folklore; the form of Theorem 1 was not found there. That search does not establish novelty.

## 6. Attack on these results

- **Theorem 1 is weak physically.** It gives existence with no control at high energy. It says which hypothesis is missing, not that
  r ≠ 0 is consistent. The weakest point is the generic-D function space of step 2. Theorem 7 has the same limit.
- **Theorems 6 and 8** control only n = 4, 5, 6, and only where all Re(X+m²) > 0. Theorem 12 covers all n with a shorter argument.
  Steps 3, 5 and 6 of Theorem 8 and steps 3 to 5 of Theorem 9 (uniform bounds, smoothing, convergence) are the places to attack; they have had one reading, by their author.
- **Theorem 14** is an existence proof with free functions, like Theorem 12. Places to attack: the smoothing (step 2), the weights and the choice of P_m (step 4), the decay of E (step 6). The second reading by its author repaired a gap in step 4 (terms of low weight need the cutoff χ(P_m x)). An independent referee
  (`../independent/review14/REVIEW.md`) found the conclusion true and the proof incomplete: gaps in steps 2, 4, 6, the several-channel limit and words with external Φ, and one false fall-off exponent. They were repaired, and a second referee
  (`../independent/recheck/RECHECK.md`) accepted the repairs except for three estimates at Re Y_a ≤ 0 in steps 2, 4 and 6. Those now follow that report's own suggestions and have been checked by the author only.
- **Theorems 24 and 25** were refereed too (`../independent/review2425/REVIEW.md`). 24 holds. 25 needed the order of limits in (a) and regularity in (b), and several statements around it were wrong: the satellite's poles, the dispersion row of the table, the spectrum of B_−, and the claim that excluding tachyons is not enough. The second referee accepted both as they now stand.
- **Theorems 2 and 26, Remark 5 and Corollary 27** were refereed (`../independent/review2_26/REVIEW.md`): correct with repairs. The referee rederived the Gram matrix of Theorem 2 and solved the pairing equations with separate code, over the rationals at five points. It found eleven points, all now repaired here: a wrong example Lagrangian in Remark 5, the massless degree count above rank 2,
  a claim about level (2,2,2) that P3 does not cover, and gaps in the wording. The repairs have been checked by the author only.
- **Theorems 28 and 30 and Corollary 29** were refereed (`../independent/review28_30/REVIEW.md`): correct with repairs. The referee rederived both with separate code. It found the t = 0 clause false without the gap condition, hypotheses of Theorem 30(b) and Corollary 29 left unstated, and errors in the worldsheet section. These are repaired here; the repairs have been checked by the author only.
- **Theorem 34** was attacked in a separate internal review (`attack34/REPORT.md` for steps 1 and 2, `attack34/STEPS345.md` for the rest), which is not an independent review. No counterexample. It found that step 4 swapped two limits, used the limit of F where its integral diverges, and missed the powers ±3/2; these are repaired above. Since then steps 1 and 2 were replaced by the argument of that report, and Lemmas A and B, which were only checked at small n, were given proofs. It was then refereed in a second internal review (`../independent/review34/REVIEW.md`): correct with repairs, no counterexample. The main gaps were in the proof of Lemma A, the strip in step 4 and the definition of the annihilator in step 5; all are repaired above. While repairing, the author found that step 5 needs Lemma A for all states of the other legs, so the earlier worldsheet proof (at most four fermions) left 10D open from n = 6 on. Lemma A now has one proof for all states, written after the review. A further internal review checked the repairs (`../independent/review34b/REVIEW.md`): correct with repairs, no counterexample. It confirmed the hard-line count diagram by diagram to n = 7 with up to six fermions, in 10D and 4D, and step 5. It found a missing gauge argument in Lemma A, the wrong matrix order and a false bound near z = 0 in the strip, the wrong sign of z for the exchanged ordering in M4, and a wrong citation. The author reran both its scripts, rederived these points and repaired them above; those last repairs have been checked by the author only.
- **Corollary 36, Proposition 37 and Remark 38** have been read by their author only. The weak point is the assumption on the halves in 36, and peculiar parity in 38.
- **Prior work on Theorems 33 and 34** was searched in a second internal review (`../independent/lit34/LITERATURE.md`). It found the 2014 paper that anticipates most of Theorem 33, two papers misdescribed under Theorem 34, and that the agreement of the pure-spinor and RNS strings is proved only up to four external fermions. All are corrected above; L2 now says which string is meant.
- **Theorems 39, 40 and 43 and Propositions 41, 42, 44 and 45** were refereed in a second internal review (`../independent/review39/REVIEW.md`): correct with repairs, no counterexample. The main gap was that non-real κ² was missed in Theorem 39 and κ² < 0 was excluded by an incomplete argument; the referee's short argument now excludes all of them. Also repaired: the crossing channels in step 2 of Theorem 39, the sign of κ in M4, the KLT kernel in Theorem 43, the module in Proposition 42, M4 for every ordering in Proposition 44(b), and an inequality in Proposition 45. One finding was wrong in part: the locus in Proposition 41(b) is not empty for large n, it only needs D ≥ 5 (momenta constructed by the author for n up to 16 in D = 10). The author reran the referee's scripts; one test in `check_prop45.py` fails because it cuts off a very slowly converging series, and it tests nothing used here. The repairs have been checked by the author only.
- **Theorem 48** has a partial referee report (`../independent/review48/REVIEW.md`; the referee has not finished): correct with repairs. The statement was too weak in three places, now repaired above: finite spin at each mass (with a counterexample otherwise, Proposition 54(a)), softness for complex s, and no massless singlet above spin 2. The detail it asked for in steps 4 and 5 is the Lemma before Theorem 55; step 7 there also shows that the pole is a colour singlet. **The Lemma and Theorems 55 and 56** were refereed in the same report: correct with repairs. The one real gap was that a pole of d is not at once a pole of the singlet channel. The referee's repair is now step 7 of Theorem 55. The report also proved that SU(2) is an exception and found the growth error in `gravsdp.py` (Proposition 53, error iii), which `gravmin.py` shared. The repairs have been checked by the author only, and Propositions 47, 49 to 52 and 54 are still unreviewed.
- **Propositions 47 and 49 to 54 and Theorems 46 and 57** have been read by their author only (for Theorem 57 attack steps 1, 3 and 6). Places to attack: steps 4 and 5 of Theorem 48 (Martin's argument, the limit t → m_1²), its assumption 4 at t = 0 and the use of the soft theorem in step 7; the graviton coupling in Proposition 51(a) and (c); the uniqueness of the top state in the singlet channel in Proposition 52(b); the hhhh amplitudes, the identical-particle factors (one was wrong until 28 December 2026) and the growth condition behind Proposition 53; the form of the string's level-N amplitudes in Proposition 49.
- **Hostile review of Theorems 35, 39, 48 and 55 to 60** (`../independent/attack58/REPORT.md`, an internal review, so not an independent one). No error in the main proofs. Three findings, each rerun by the author and repaired above: "massive states" had to be "a massive pole in the single traces" (Theorems 48, 57, 59); the claim that external gravitons exclude the mixture of Corollary 60 was wrong as argued (Proposition 51(c)); Theorem 35 used supersymmetry at n = 4 and needed one more clause in D = 4. The repairs have been checked by the author only.
- **Proposition 61** has been read by its author only.
- **Theorems 58 and 59 and Corollary 60** have otherwise been read by their author only. Places to attack: step 1 of Theorem 58 (independence of the exponentials, the closing of the circle), its use of Theorem 39 with massive poles anywhere, and the massive couplings in Corollary 60.
- **Theorem 35** was attacked in `../independent/attack58/` and again in `../independent/attack100/`, which confirmed it and replaced the extra assumption for D = 4 by five gluons. `../independent/attack104/` confirmed that step.
- **Theorem 33** was refereed in a second internal review (`../independent/review33/REVIEW.md`): conclusion right, proof incomplete. It found that the second pairing rule in step 1 was missing, that the comparison with arXiv:2610.10712 was wrong, and a factor 2 in the definition of E. All are repaired above; nobody but the author has read the repaired text. Place to attack: whether hypothesis G4 is natural.
- **Theorems 31 and 32** have been read by their author only. Places to attack: steps 2 and 5 of Theorem 31, and the choice of the pairing rule.
- **Theorem 7** relies on known free massive spin-j Lagrangians in D dimensions (cited, not rederived) and on step 2's estimate, which is a
  sketch-level argument compared with the rest of this file.
- **Theorem 2 depends on the n-point form.** It says nothing about r ≠ 0 except Corollary 3. The physical inputs are that mirrored
  orderings are conjugate and that φ is one self-conjugate field.
- **Continuation.** For some m² the residues sit at unphysical momenta. Only products of three-point couplings are used, as in all
  the papers above; no positivity of a momentum factor enters, since powers of κ are stripped off.
- **OPEN.** (i) m² = −1, r ≠ 0 with a high-energy bound at seven points or more (six: Theorem 21). (ii) A reason for residue pairing (Theorem 24) that does not assume the monodromy phases of Theorem 25, or a proof that none exists. (iii) The size of ε in Corollary 3. (iv) Whether the coupled system φφφφ, AAφφ, AAAA at m² = −1 excludes r ≠ 0 in D > 4 (in D = 4 kinematics it does not, Theorem 18). (v) Independent review of the proofs other than Theorems 2, 14, 24, 25, 26, 28 and 30. (vi) A proof for all r that excluding K ≥ 1 alone forces r = 0. (vii) A derivation of pairing from causality or unitarity. (viii) Theorem 31 without the gap condition in the sign rule. (ix) A version of Theorem 26 for the superstring and for closed strings.
