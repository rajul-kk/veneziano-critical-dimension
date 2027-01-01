# Where the gluon chain and the gravity chain meet

By hand, with exact checks: `python -B -X utf8 meet.py` (a second). A hostile review ([attack102](../independent/attack102/report.md)) found no fatal error in the first version, gave it 4 (novelty 3), and proposed the stronger version Ω′ below (its estimate: 4.5, novelty 3.5). Ω′ has been checked only by that reviewer and by the author.

- **Gluon chain:** Theorem 43 in [MULTIPARTICLE.md](../multiparticle/MULTIPARTICLE.md), then [FORCE.md](FORCE.md) and [GROUP.md](GROUP.md). From gluon scattering in ten dimensions to open strings, 32 colours and gravity of a fixed strength.
- **Gravity chain:** [EQUATION.md](EQUATION.md), [BOUND.md](BOUND.md), [RANKS.md](RANKS.md), [NINERANK.md](NINERANK.md). From gravity with 16 supercharges to the number of vector multiplets and the charge lattice.

They meet at the group SO(32) and at one number, the strength of the trace of F⁴.

## Theorem Ω′

*Assume:*
- **O1.** *A theory in ten flat dimensions with 16 supercharges and gravity.*
- **O2.** *One gauge factor is SU(n), SO(n) or USp(n), of rank at least 3. Its gluon trees are those of the open superstring (case 2 of Theorem 59), with couplings g, κ and slope α'.*
- **O3′.** *On a large circle without a twist the F⁴ coefficient obeys the equation of EQUATION.md, and its only singularities are W bosons, the momentum modes of ten-dimensional massless vectors.*

*Then:*
1. *The gauge algebra is so(32), and there are no other vector multiplets.*
2. *At every coupling the coefficient of Σ_i τ(f_i) is g⁶/(2¹¹π⁵κ²), where τ(F) = F⁴ − ¼(F²)² and f_i are the canonical Cartan fields.*
3. *κ²α'²/g⁴ = 1/(2⁹π⁷).*

*Not used: finite volume, a charge lattice, duality, anomalies, loops of massive open strings.* κ² = 8πG, the action is −F²/4, and tr T² = 1 in the vector representation.

*Proof.*

1. *Average over Wilson lines.* They are periodic by gauge invariance in ten dimensions. The averaged equation gives

       x²F̄(x) = (Cρ/15) Σ_q (q·x)⁶,  C = √π (4π)^(−9/2) √(2/a),

   summed over all roots of the ten-dimensional group, with ρ proportional to the radius and √(2/a)|q| the unit of W masses. The weights are equal, because every root has every momentum on the circle.
2. *The group.* The right side must be divisible by x². Lemma 1 of BOUND.md excludes neutral directions, and Lemma 2 allows a second simple factor only if each one alone gives a multiple of (x²)³. Divisibility for so(2N+1) needs 2N + 1 = 32, for sp(N) 2N + 64 = 32, for so(2N) 2N = 32, and it fails for su(n), n ≥ 4. (Checked to rank 20, all ranks by Lemma 3.) So the algebra is so(32). It does not give a multiple of (x²)³, so nothing else is there.
3. *The constant.* For D16, Σ over all 480 roots of (q·x)⁶ is 60 p₂p₄ (p_n = Σx_i^n). So F̄ is a multiple of p₄, up to homogeneous solutions. These are ρ^(−5)(x²)² and a constant times (x²)², both without p₄. So the p₄ part is linear in ρ with a fixed coefficient for every dilaton, and in ten dimensions it does not depend on the dilaton. It is Σ_i τ(y_i)/(128π⁵a) with y_i = g f_i/√2.
4. *The unit of W masses.* Reduce e^(−2φ)(R/2κ² − F²/4) on a circle at fixed nine-dimensional dilaton. The scalars have the metric (d ln R)²/κ² + dA²/R², and a W boson has mass gA/R. On unit hyperbolic space this gives 1/a = g²/(4κ²). Together with step 3 this is part 2.
5. *The disk* gives the symmetrised trace (1/g²)(2πα')²/8 · Str τ(F), which is g²π²α'²/4 · Σ_i τ(f_i) in the Cartan algebra. The dilaton can be taken to weak string coupling, where this is the leading term. Equality with part 2 gives part 3. ∎

Rank 3 cannot be lowered to 2 by this argument: in rank 2 every such sum is divisible by x².

## Addition with finite volume

If moreover the theory in d = 9 obeys B1 and B2 of BOUND.md, the charge lattice is II_{17,1}, by XX. Its projection at the so(32) cusp is D16⁺, so some state, possibly wound around the circle, has a charge in a spinor class of so(32). A second limit has the roots E8 + E8. B2 already demands charges under the B-field, which no open string carries. The output is only their colour class and that the lattice is unimodular. In the script the loop integral over II_{17,1} gives the same constant as step 3.

## What is known and what is new

- *The number, and the logic behind it, are known.* Tseytlin ([hep-th/9510173](https://arxiv.org/abs/hep-th/9510173), p. 7) says that field theory fixes the BF⁴ terms and that supersymmetry then fixes F⁴. In numbers: anomaly cancellation gives g⁶/(2¹¹π⁵κ²) as well (computed in attack102).
- *Both dual limits have been argued from general principles* by Bedroya and Hamada ([2303.14203](https://arxiv.org/abs/2303.14203), sections 5.1 and 5.2).
- *That 16 supercharges and anomalies leave SO(32) and E8 × E8* is known ([1006.1352](https://arxiv.org/abs/1006.1352)). States of type I in the spinor class are known too (Sen, 1998).
- *Possibly new:* the anomaly is replaced by the F⁴ equation, in ten dimensions, and joined to gluon trees that were themselves derived. Not found in five short searches.

## What the agreement with Theorems I, J and BB means

They find the same number from the one-loop amplitude with gluons on two edges. It is a check of the factors 2 and π in both chains. It is not independent evidence, because both describe the type I string. The route here uses no sum rule, so it does not depend on the growth condition I2 of Theorem I.

The single trace does not tell case 2 from case 3 of Theorem 59: the heterotic SO(32) string has the same single-trace term, at one loop. The order in the coupling does: κ² ~ g⁴/α'² in case 2 and κ² ~ g² in case 3. For case 3 see [HETEROTIC.md](HETEROTIC.md).

## Weak points

- O3′ assumes that no other light charged states appear at large radius.
- 16 supercharges and gravity are assumed. The gluon chain by itself does not need the first and derives the second.
- USp(32) and U(32), which the gluon chain also allows, have no 16 supercharges.
