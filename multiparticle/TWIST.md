# The counting rule from three particles and high energy

By hand. Checks: `python -X utf8 twist.py` (seconds). Refereed ([report](../independent/attack110/report.md)): correct with repairs, which are included here but were not checked again. Concerns hypothesis (R) of [the gluon paper](../paper/main.pdf). Related: [EXCHANGE.md](../tendim/EXCHANGE.md) treats four-particle trees; here all n are treated at once and the input at low points is a statement about three particles.

**What this is worth.** The high-energy condition T3(c) is the monodromy relation in another form: given T1, T2, T3(a) and T3(b), it holds for all trees if and only if the relations do (Remark below). So the counting rule is reformulated, not derived from something weaker. The four-particle case is known, with the same proof: Wan, Wang and Zhou, [2610.27084](https://arxiv.org/abs/2610.27084), section 4.3, who also derive the parity rule there. What we did not find elsewhere is the statement for all n with massive external states and no worldsheet.

## Setting

Trees of one gluon (leg 1) and n − 1 arbitrary states of the tower, that is, of the states that occur as poles of gluon trees. Units α' = 1, s_1j = 2 p_1·p_j, also for massive j. Fix the order (2, …, n), let A_k be the amplitude with leg 1 in slot k and Σ_k the sum of s_1j over the legs before that slot. Boosts are those of the paper: legs 1 and 2 are boosted at fixed P = p_1 + p_2, so for j ≥ 3 s_1j = −c_j z + … − d_j/z, with c_j, d_j > 0 for 3 ≤ j ≤ n − 1. For the slot after leg j write C_j = c_3 + … + c_j.

- **T1 (factorisation).** Poles are simple and planar, at levels N = 0, 1, 2, …, and the residues are products of smaller trees of the tower.
- **T2 (parity alternates).** *A(1, Y, X) = −(−1)^{N_X − N_Y} A(Y, 1, X) for a gluon and two tower states.* Given reflection symmetry, and since the tower is connected by gluon emission, this says that all states of level N have reflection parity −(−1)^N. Only the relation itself is used. In colour language: symmetric and antisymmetric states alternate from level to level.
- **T3 (high energy).** For every n ≥ 4 and all states there is a non-empty open set of real momenta and boosts, with c_j, d_j as above, on which the following holds for z → ∞ and for 1/z → ∞, for all polarisations, those of legs 1 and 2 being boosted too:
  - (a) away from discs of a small fixed radius around the poles, every A_k is bounded by e^{const |z|}, and by a power of |z| on the real axis;
  - (b) in the two orderings with 1 and 2 adjacent, A = O(|z|^b) on the imaginary axis with b < 0;
  - (c) in the ordering with 1 after leg j, 3 ≤ j ≤ n − 1, log|A(±iy)| ≤ −πC_j y + o(y).

T3(b) says that the Regge trajectory falls below zero somewhere. This excludes Yang-Mills theory, where b = 1. T3(c) says that orderings in which 1 and 2 are not neighbours are exponentially small, with a fixed rate. T1 to T3 are assumed for every relabelling. For the string b = 1 − s_12 + N_2, with N_2 the level of leg 2, so the open set has s_12 > 1 + N_2.

## Theorem AB

*Under T1 to T3, Σ_k e^{±iπΣ_k} A_k = 0 for every n and all tower states.*

*Proof.* Let W_n = Σ_k e^{iπΣ_k} A_k. The other sign is the same. Induction on n.

1. *n = 3.* W_3 = A(1,Y,X) + e^{iπ s_1Y} A(Y,1,X). On shell s_1Y = N_Y − N_X, an integer. So W_3 = 0 is T2.
2. *W_n has no poles.* A pole lies in a channel {1} ∪ B | rest, with B a block of neighbours, 1 ≤ |B| ≤ n − 3. (Every planar channel has this form: take for B the part of leg 1's side.) Only the slots inside or at the ends of B have it. There Σ_k = Σ_0 + Σ'_k with a common Σ_0. The residue of W_n is

   e^{iπΣ_0} Σ_X [Σ_{k in B} e^{iπΣ'_k} A(1 in slot k; B, X)] A(X, rest).

   The bracket is W for the legs 1, B, X, with |B| + 2 ≤ n − 1 legs, at its own on-shell momenta. It vanishes by induction. If B contains the start of the order, use Σ_j s_1j = 0: a rotation only changes the common phase.
3. *Growth.* So W_n is holomorphic in z on ℂ \ {0}. Write W_n = h(z) + O(1/z) at infinity with h entire. On the real axis the phases have modulus one and h is bounded by a power (T3(a), and the maximum principle on the small discs). The phase of the slot after j has modulus e^{πC_j y} at z = iy and e^{−πC_j y} at z = −iy. By T3(b) and (c) log|h| ≤ o(|y|) on both halves of the imaginary axis.

   So h has exponential type, and its indicator is ≤ 0 in the four directions of the axes. Neighbouring directions are π/2 < π apart, so it is ≤ 0 everywhere, and h has type zero. Being bounded by a power on the real axis, h is a polynomial (Phragmén and Lindelöf in the two half-planes).
4. *Vanishing.* At z = −iy the terms with 1 and 2 not adjacent are exponentially small, and the two others are O(|z|^b). So W_n = O(|z|^b) there, with b < 0. The same holds for z → 0. A Laurent polynomial that vanishes at both ends is zero. So W_n = 0 on an open set of momenta, and hence everywhere, since the momenta with given masses form an irreducible variety (n ≥ 4; not written out).

The same argument with any other gluon in place of leg 1, and any order of the rest, gives all the monodromy relations. ∎

*Open set of momenta.* Take real null q, q̃, legs 3, …, n − 1 with energies of one sign, and leg n such that P = −Σ_{j≥3} p_j is orthogonal to q and q̃. P is spacelike, and s_12 can be as large as we like.

**Remark (T3(c) is equivalent to the relations).** At n = 4 the relation reads A(1,2,3,4) + e^{iπs_12}A(2,1,3,4) = −e^{iπ(s_12+s_13)}A(2,3,1,4). With s_13 = −c z the last amplitude is e^{−πcy} times the adjacent ones in modulus at z = iy, and the other sign gives the same at z = −iy. So the relations and T3(b) give T3(c). For all n the same follows from the string version of the Kleiss-Kuijf relations ([0907.1425](https://arxiv.org/abs/0907.1425); [1002.5029](https://arxiv.org/abs/1002.5029), section 3.3, for shifts). Theorem AB is the converse.

**Corollary.** *Let 4 ≤ D ≤ 10 and assume T1 to T3 and the hypotheses (P) and (G) of the paper. Then the gluon trees are those of the open superstring, A = F A^YM.* This is Theorem 1.2 of the paper, whose input is the monodromy relations. So the counting rule is not needed. In D = 10 it follows, since F A^YM obeys (R) (Proposition 2.2 there). Yang-Mills theory itself is the separate case without massive poles.

## Is this more basic?

| Before: (R) | Now |
|---|---|
| two linear relations at every n, unknown coefficients | none assumed |
| regular coefficients where two channels meet | none assumed |
| gluons only | all tower states, with factorisation on them |
| spacing and phases come out | integer spacing and alternating parity are put in |
| growth as in (G) | in addition T3 |

So identities for infinitely many n are traded for one three-particle rule and infinitely many inequalities at high energy (every n, every slot, every state). T2 says that the residues of W vanish, T3(c) that the rest vanishes. It is a trade, and it does not show that the new input is weaker. Two things are lost: the even spacing is now an input, and Yang-Mills is not covered by the same theorem.

*T2 is necessary*, being the relation for n = 3. It does real work: satellite terms, of the kind that blocked earlier attempts (Proposition 45), in their simplest four-point form Γ(s+N)Γ(t+N)/Γ(s+t+2N), violate it for N = 1, 2, 3 (exact check). Which of T1 to T3 the six-point satellites of Proposition 45 violate was not worked out; the theorem says that at least one fails.

*T3(c) is where the string's phase enters.* T2 is not enough. At four points insert

g(x) = x²(1−x)²/(1−x+x²)³

in the disk integral. g is invariant under x → 1−x and x → x/(x−1), so the exchange of two legs still gives a sign at every level, and T2 holds in the sense of four-gluon residues. But the poles of g at e^{±iπ/3} spoil the relation. The non-adjacent ordering then falls like y² e^{−2πy/3} instead of e^{−πy}. (The poles give this; the numerical rate is 0.668π once y² is divided out, and 0.52π to 0.59π if it is not.) So W is then a non-zero entire function, and of T1 to T3 for four gluons only T3(c) excludes it. For factors w(x) that do not depend on the momenta and have this symmetry, 2π/3 is the border: any larger rate forces w to be constant (report, finding 8). For general w this is open.

*The string obeys T3(c)*, by the Remark, once it obeys T3(b). As a direct check, the rates for the five-point disk integrals, c = (1, 0.7), come out as 1.09π and 1.79π for y between 1.5 and 3, against 1π and 1.7π. The excess is the size of a power of y. The adjacent ordering shows an excess 0.06π in place of 0. This uses different momenta for the different orderings. At common momenta, three choices, the referee found T3(b) with exponents near −s_12 and T3(c) with rates within 0.02π of πC_j (`../independent/attack110/five.py`).

## Weak points

- T3(c) contains the number π, tied to the level spacing, and is equivalent to the conclusion. It is the all-n form of condition W in EXCHANGE.md, where it was read as a causality condition along the string (Theorem V). That reading was not redone here.
- T1 to T3 are assumed for all tower states as external legs, not only for gluons.
- T3(a) for the string is only sketched at n ≥ 5. T3 was not tested for massive external legs or at n = 6.

## Earlier work

| Source | Overlap |
|---|---|
| [2610.27084](https://arxiv.org/abs/2610.27084), section 4.3 | the case n = 4, same combination and same proof |
| [1004.3417](https://arxiv.org/abs/1004.3417) | the field-theory analogue: BCJ relations by induction on factorisation and the better decay of non-adjacent shifts |
| [1002.5029](https://arxiv.org/abs/1002.5029), section 3.3 | exponential decay of non-adjacent shifts, derived from monodromy |
| [1402.6356](https://arxiv.org/abs/1402.6356) | "It would be interesting to see if the string monodromy relations could also be derived from a non-adjacent BCFW shift." Theorem AB is an answer, given T2 and T3 |

Plahte's paper of 1970 and the old literature on twists and signature were not accessible, so a version there is not excluded.
