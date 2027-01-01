# The one-loop four-gluon amplitude from the trees, and why fermions follow

Continues [TENDIM.md](TENDIM.md). Checks: `python -X utf8 loop.py` (two seconds). By hand. A hostile referee (`../independent/attack65/REPORT.md`) rebuilt the loop without theta functions and confirmed Theorem E given Assumption E; the text below includes the repairs. D = 10, string branch of Theorem 43, throughout.

**Purpose.** Theorem B of TENDIM.md assumed that the one-loop strip can be read as closed-string exchange, with a condition on the closed spacing. Both are replaced here. The price is an assumption on trees (E below).

## Lemma 1: gluon trees see every bosonic state

*The states that appear in the gluon trees at all massive poles are the full light-cone space V = Fock(8 oscillators) ⊗ L(v), with 8, 128, 1152, 7680, ... states. L(v) is the vector module of the affine algebra so(8) at level 1.*

*Proof.* The trees are those of the open superstring (Theorem 35), so the exchanged states lie in V. Emit gluons with k⁺ = 0 and complex null transverse momentum k; this is a limit of the analytic trees. The emission operator is ε^i(Ẋ^i + k^j ψ^jψ^i)e^{ik·X}. At k = 0 its modes are the oscillators. The part linear in k gives, up to products of oscillators, the modes of ψ^iψ^j, which are the level-1 so(8) currents. V is irreducible under oscillators and currents, and it contains the gluon. So no part of V decouples. ∎

*Check.* Currents acting on the 8 gluon states reach all 64 and 288 fermionic-oscillator states at the first two levels. The covariant count 128 is in `tendim.py`.

## Theorem D: which other open strings can exist

**Assumption E.** For every open-string state,
- E1. emission of k⁺ = 0 gluons obeys the same commutation relations as emission from a gluon;
- E2. energies are bounded below, norms are positive, each level is finite;
- E3. the spectrum is Poincaré invariant in ten dimensions, and the Lorentz generators are built from these same operators, as they are on V (no further internal structure);
- E4. half-integer spin means fermion;
- E5. emission from the other edge of the strip obeys the mirror rules; open strings carry two colour indices.

E1 is expected from the tree rules for amplitudes with two arbitrary legs: exchanging two neighbouring gluons with 2α'k₁·k₂ an integer changes the amplitude by the residue of their common pole, and that residue is fixed by the gluon amplitudes. [TWOLEGS.md](TWOLEGS.md) carries this out: E1, E3 and the mirror half of E5 follow from the exchange rule for legs that are not gluons (which Theorem 43 does not give), growth, positivity and ten-dimensional Poincaré invariance. Poincaré invariance is needed: strings between a D9 and a D1 brane obey the same rule at one end and are none of the four sectors.

**Theorem D.** Every open-string sector is a sum of four: o, v, s, c, with n_o, n_v, n_s, n_c copies per colour-matrix entry (averaged over entries). Their levels are integers above α'M² = −1/2 (o) and 0 (v, s, c). The sectors v, s, c have equal numbers of states at every level: 8, 128, 1152, 7680, .... The sectors s and c are fermions.

*Proof.* By E1 and E2 a sector is a positive-energy unitary module of the oscillators and of so(8) at level 1. The integrable modules are o, v, s, c, with lowest weights 0, ½, ½, ½. By E3 the mass operator is α'M² = N + h − ½ on each. Triality of so(8) permutes v, s, c. ∎

## Theorem E: the loop decides

**Theorem E.** Assume E, no open tachyon, that the massless bosons are the gluons only, and that the one-loop four-gluon amplitude has no tachyon pole in the channel between the two edges of the strip. Then n_o = 0, n_v = 1 and **n_s + n_c = 1**, as averages over colour-matrix entries: one tower of fermions, starting with one massless Majorana-Weyl spinor, for each tower of bosons, and the totals match at every level. (Entry by entry this can fail: in the U(32) theory some entries carry only bosons and others only fermions.)

*Proof.* n_o = 0 and n_v = 1 are immediate. Sew the loop from the trees (Lemma 1: over all of V). Put gluons 1, 2 on one edge and 3, 4 on the other, with a_ij = 2α'k_i·k_j. For ε₁ = ε₂ and ε₃ = ε₄, orthogonal to each other and to all momenta, the integrand in the closed variable q is a common factor times

Σ_ν c_ν θ_ν(0)⁴/η¹² · [P₁₂P₃₄ − a₃₄S₃₄²P₁₂ − a₁₂S₁₂²P₃₄ + S₁₂S₃₄(a₁₂a₃₄S₁₂S₃₄ − a₁₃a₂₄S₁₃S₂₄ + a₁₄a₂₃S₁₄S₂₃)],

P = −∂²ln θ₁ and S_ν = θ_ν(w)θ₁'(0)/(θ_ν(0)θ₁(w)). The bosons v give c₃ = 1, c₂ = −1, and each fermion tower gives c₄ = −1. (The parity-odd part vanishes: four gluons have only seven independent vectors.) As q → 0 the terms ν = 3 and ν = 4 both tend to

(1 − a₁₂)(1 − a₃₄)π⁴/(sin²πx₁₂ sin²πx₃₄),

multiplied by the growing factor of a closed state with α'M² = −2. So the tachyon pole has the coefficient (1 − n_s − n_c)·K², where K is the integral over one edge,

(1 − a)∫₀¹ sin(πx)^{a−2}dx = −2Γ((a+1)/2)/(√π Γ(a/2)), equal to −1 at the pole, a = 2.

It is not zero, so n_s + n_c = 1. ∎

**The amplitude.** With one fermion tower the sum over ν does not depend on q or on the positions: it is −32π⁴a₁₃a₁₄, the value of t₈F⁴ for these polarisations. This is the known open-superstring loop. For bosons alone it varies with both. (`loop.py`: 15.7248 at six points, against 4.6 to 52.)

**Gravity.** The next closed level is massless. Its pole at s = 0 has residue proportional to −a₁₃a₁₄ → +a₁₃², with the same sign as a positive-norm exchange. Two powers of a₁₃ mean exchange of a massless spin-2 state between the two edges. So the loop of the gluon trees contains the graviton. This too is a known fact about the string, here obtained without putting closed strings in. [FORCE.md](FORCE.md) shows that no other state can cancel this pole, and that the absence of a closed tachyon is not needed for it.

**Consequence for TENDIM.md.** Theorem C can start from Theorem E in place of Theorem B. The strip's duality and the closed spacing are then replaced by Assumption E and one condition on one amplitude.

## What is assumed, plainly

E is strong, and the absence of a closed tachyon is assumed too. It says that other open strings respond to gluons as the gluon tower does, which is close to assuming a common worldsheet theory. It is a statement about trees. [TWOLEGS.md](TWOLEGS.md) derives most of it from exchange relations for two arbitrary legs, which are themselves assumed. A hostile review found no error in that proof. D = 10, colour matrices, and the absence of extra massless bosons are also assumed.

**Known:** that no tachyon requires fermions, for closed strings (Dienes, [hep-th/9402006](https://arxiv.org/abs/hep-th/9402006)); the emission algebra, the four modules, triality, the loop and its poles, and type 0 strings as the case n_s + n_c = 0. **New as far as found (short search):** using them to go from bootstrapped gluon trees to the existence, number and full spectrum of the fermions.
