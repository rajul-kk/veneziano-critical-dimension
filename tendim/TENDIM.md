# From gluon rules to fermions and rank-32 gauge groups

Status: by hand, with numerical checks in `tendim.py` (about two seconds). Attacked by a hostile referee (`../independent/attack65/REPORT.md`): no fatal error, repairs included below. Not in Lean. Continued in [LOOP.md](LOOP.md), which replaces the assumptions of Theorem B. It builds on Theorem 35 of `../multiparticle/MULTIPARTICLE.md`, which has not had a second internal review either.

**In one paragraph.** Theorem 43 says that gluon trees obeying a counting rule and a softness condition are those of Yang-Mills or of the open superstring. Here the string branch is pushed further. Positive norms give D ≤ 10. If the one-loop vacuum strip has no tachyon in either channel, and the closed-string levels are spaced more widely than the open ones, then bosons and fermions match in number at every mass level. In D = 10 the massless fermions are then exactly one Majorana-Weyl spinor per colour-matrix entry. For one simple colour group (or U(N)), cancelling the gauge anomaly leaves SO(32), USp(32) and U(32), each with one fermion representation. These are the three known tachyon-free open-string theories in ten dimensions. Only the first is supersymmetric.

## Proposition A: at most ten dimensions

*Under hypotheses (N) of Theorem 35 at n = 3, 4 in any D ≥ 5, and with positive norms, a massive branch exists only for D ≤ 10.*

*Proof.* The n = 4 part of the proof of Theorem 35 uses only A_3 and four-point input, and never D ≤ 10. It gives A_4 = Γ(1+s)Γ(1+t)/Γ(1+s+t) · A_4^YM. At the first massive level the residue is t₈F⁴ times a positive constant. It contains one spin-0 state whose norm is a positive number times (10 − D). ∎

The last fact is known: [arXiv:2201.11575](https://arxiv.org/abs/2201.11575). Yang-Mills itself survives in every D. We do not claim that each D ≤ 10 is consistent.

*Check.* The number of states two gluons reach at level 1, from the rank of the residue: 7, 14, 25, 41, 63, 92, 128 for D = 4, ..., 10, all of positive norm. This equals the count from D − 2 transverse oscillators plus, below D = 10, a super-Virasoro vacuum module. For D = 11 and 12 exactly one state has negative norm.

## Theorem B: bosons and fermions match at every level

**Setting.** Oriented strip (annulus) with both ends on the same branes, in a flat bulk of dimension D > 2. Let a_n = (bosons − fermions) at open level α'M² = n, per colour-matrix entry squared, and

f(τ) = Σ a_n e^{2πinτ}, g(τ) = (τ/i)^{D/2−1} f(−1/τ).

**Hypotheses.**
- B1. Open levels are integers ≥ 0 (no open tachyon) and f converges for Im τ > 0.
- B2. *Closed exchange:* g is a sum of e^{2πiμτ} with μ = α'M_c²/4 in δ + ℤ/λ for some fixed δ, and all μ ≥ 0 (no closed tachyon). The power D/2 − 1 is the momentum integral of closed-string propagators.
- B3. λ < 4, that is, closed M² levels are spaced by more than the open spacing 1/α'.

**Theorem B.** Then a_n = 0 for every n.

*Proof.* Suppose f ≠ 0. Put k = 1 − D/2 < 0 and u(τ) = log|f(τ)| + (k/2) log Im τ.
1. u is unchanged by τ → τ + 1. In the variable τ' = −1/τ it equals log|g(τ')| + (k/2) log Im τ', which is unchanged by τ' → τ' + λ.
2. Start at any τ. Alternately move it to |Re τ| ≤ 1/2 and to |Re τ'| ≤ λ/2. The first move keeps Im τ. The second keeps Im τ', and since Im τ = Im τ'/|τ'|² it raises Im τ. If Im τ grew without bound, u would tend to −∞ along the sequence (f is bounded near i∞), but u is constant along it. So Im τ converges and the points have a limit point in the set K where |Re τ| ≤ 1/2 and |Re τ'| ≤ λ/2 (a limit outside K would allow a further move of definite gain). Hence every value of u is taken on K.
3. The second condition reads |Re τ| ≤ (λ/2)|τ|². On the real axis it allows only 0 and |x| ≥ 2/λ > 1/2. So K reaches the boundary only at i∞ and at 0. At i∞ f is bounded and (k/2) log Im τ → −∞. At 0 the same holds for g. So u has a maximum.
4. Where f ≠ 0, Δu = −(k/2)/(Im τ)² > 0, so u has no local maximum. Contradiction. ∎

For λ = 1, 2, 3 this is the textbook fact (applied to strings by Dienes, see below) that a form of negative weight on Γ₀(λ), which has two cusps, vanishes if it is regular at both. The argument above also covers other λ and odd D.

**The bound is sharp.** For λ = 4 take f = θ₃(2τ)^{−(D−2)} = (Σ e^{2πin²τ})^{−(D−2)}. It has integer levels, closed spacing exactly 1/4 in μ, no tachyon in either channel, and is not zero. For D = 10 it starts 1, −16, 144, −960, .... This is the oscillating pattern called misaligned supersymmetry.

**Bosons alone fail, as they should.** With only the bosons of the superstring in D = 10 (8, 128, 1152, ...) the closed channel starts with ½ at μ = −½: a closed tachyon. This is the D-brane of type 0 theory, whose gluon trees are the superstring's. So B2 cannot be dropped, and gluon trees alone never force fermions.

**What B2 means.** It is open-closed duality for the vacuum strip, and it is a real assumption. The gluon rules do not supply it, nor the closed spacing. The superstring has λ = 1 and type 0 strings have λ = 2.

**What it does not say.** It concerns the strip only. The Möbius strip of an unoriented theory can break the match at order N against N². So "bosons = fermions on the strip" is not supersymmetry.

## Theorem C: the massless fermions and the gauge group in D = 10

**Extra hypotheses.** Bulk and gluons in D = 10. The massless bosons are the gluons only (part of N2). Open strings carry two colour indices. Spin and statistics are related as usual. The colour group is U(N), SO(N) or USp(N), a single factor, with N ≥ 6 (N ≥ 7 for SO(N)) so that tr F⁶ is independent of lower invariants. (Products of groups escape: a cycle of U(N)⁴ with fermions between neighbours, plus U(2N), passes Theorem B's hypotheses for any N.) Anomalies are cancelled by exchange of forms (Green-Schwarz), which removes products of traces but not tr F⁶.

**Theorem C.** On the string branch:
1. There is exactly one massless Majorana-Weyl spinor per matrix entry, to leading order in N.
2. The gauge group and fermions are one of: SO(32) with the antisymmetric (adjoint), USp(32) with the antisymmetric, or U(32) with the antisymmetric and its conjugate.
3. In the SO(32) case the massless theory is ten-dimensional super-Yang-Mills. In the other two the fermions are not in the adjoint, and it is not supersymmetric in the ordinary (linear) sense.

*Proof.*
1. Theorem B gives 8 massless fermionic states per entry, to match the 8 gluon polarisations. A half-integer-spin representation of Spin(8) has dimension at least 8, with equality only for 8_s and 8_c. So it is one of these.
2. With one chiral spinor per entry, the fermions fill the adjoint of U(N), or the symmetric or antisymmetric tensor (with conjugate for U(N)). The coefficient of tr F⁶ in Tr F⁶ is 2N for the adjoint of U(N), N − 32 for the antisymmetric tensor and N + 32 for the symmetric one. It must vanish, and singlets cannot help. Only N = 32 with the antisymmetric tensor is left.
3. For SO(N) the antisymmetric tensor is the adjoint. Yang-Mills with one adjoint Majorana-Weyl spinor in D = 10 is supersymmetric at the two-derivative level. ∎

The coefficients are standard; `tendim.py` refits them numerically. The remaining anomaly conditions are known to hold in all three cases and are not used here.

**Consistency.** The known theories obey Theorem B: in each of the three, the strip vanishes at order N² although two of them are not supersymmetric.

## The chain

| Step | Extra input | Output |
|---|---|---|
| Theorem 35 at four points, any D, then A | exchange relations, no tachyon, softness, positive norms | Yang-Mills, or strings with D ≤ 10 |
| Theorem 43 | D = 10, counting rule in place of the relations | Yang-Mills or superstring gluon trees |
| B | strip without tachyons, closed spacing > open spacing | bosons = fermions at every level |
| C | D = 10, one simple colour group or U(N), only gluons as massless bosons, anomaly freedom | SO(32), USp(32) or U(32), and their massless fermions |

Not derived: D = 10 exactly (the superstring compactified to fewer dimensions has the same gluon trees), the strip's duality property, the closed spacing, supersymmetry of the massive levels, the size of any coupling.

## Prior work and what is new

- Positivity giving D ≤ 10: [2201.11575](https://arxiv.org/abs/2201.11575).
- No tachyon implies that bosons and fermions cancel *asymptotically*, "not necessarily level by level": Kutasov and Seiberg for closed strings, [hep-th/0010154](https://arxiv.org/abs/hep-th/0010154) for open ones. Sector-averaged versions for orientifolds: [2012.04677](https://arxiv.org/abs/2012.04677), [2308.09757](https://arxiv.org/abs/2308.09757). hep-th/0010154 also notes an exact level-by-level match for electric plus magnetic branes of type 0. None of the three states a spacing condition (keyword search).
- **Exact vanishing is not new in itself.** Dienes, [hep-th/9402006](https://arxiv.org/abs/hep-th/9402006), section 3.1, proves that a function of negative weight that is an eigenfunction of both modular moves and has no tachyon has all a_n = 0, and applies it to strings. The threshold λ = 4 is in essence Hecke's.
- The three theories, their anomaly cancellation, and the N ± 32 coefficients are all known.
- New as far as found: the physical reading of the spacing condition in Theorem B, and the chain as a whole. The ingredients are elementary or known. The search was short, so novelty is not settled.

## Rating

Theorem B alone: 3. The chain including LOOP.md: 4 to 4.5 according to the hostile referee; the author's first guess of 6.5 was too high. [TWOLEGS.md](TWOLEGS.md) then derived Assumption E from trees with two arbitrary legs, and [FORCE.md](FORCE.md) derived gravity with a minimum strength. A second hostile review gives the whole chain 5.5.
