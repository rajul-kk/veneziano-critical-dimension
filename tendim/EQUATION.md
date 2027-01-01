# The F⁴ equation without strings

By hand, with exact checks: `python -B -X utf8 equation.py` (seconds). A hostile review ([attack98](../independent/attack98/report.md)) confirmed the equation and its numbers and found one gap in the proof and a wrong claim of novelty. Both are repaired here. The repaired text has not been reviewed again. It replaces the first part of assumption B3 of [BOUND.md](BOUND.md), not all of it. Rating: 3.

## Setting

16 supercharges with gravity in d dimensions, 4 ≤ d ≤ 9, k = 10 − d, and N vector multiplets besides the k vectors of the gravity multiplet. The moduli space is locally SO(N,k)/(SO(N) × SO(k)). Indices a, b, … run over N, hatted indices over k. D_{eâ} is the covariant derivative with the normalisation D = ½∂/∂θ of [GAUSS.md](GAUSS.md). F_abcd(φ) is the symmetric coefficient of t₈F^aF^bF^cF^d.

## Theorem ZZ

*Assume:*
- **Z1.** *The two-derivative action is that of half-maximal supergravity, and the terms with four derivatives are supersymmetric.*
- **Z2.** *Contributions of supergravity loops to F are left out (they matter in d = 4, where they add constants). Derivatives are taken at fixed dilaton Φ.*

*Then, for N ≥ 2,*

D_{[e}^â F_{a]bcd} = 0,

D_{(e}·D_{f)} F_abcd = ((2 − k)/4) δ_{ef}F_abcd + (4 − k) δ_{(e|(a}F_{bcd)|f)} + 3 δ_{(ab}F_{cd)ef} + c' δ_{(ab}δ_{cd}δ_{ef)}

*where c' does not depend on the moduli of SO(N,k)/(SO(N) × SO(k)), but may depend on Φ. For d ≥ 5 a shift of F by c(Φ) δ_{(ab}δ_{cd)} removes it. In d = 4 it cannot be removed.*

*No string computation enters. All numbers follow from the algebra of so(N,k).*

*Proof.*

**1. Local vertices.** Expand around a point of the moduli space. Consider a local supersymmetric vertex of n free vector multiplets with the dimension of F⁴φ^{n−4}. Reduce it to four dimensions, where the multiplets are those of N = 4. Such a vertex is the top component of a multiplet of the N = 4 algebra made of n fields. The dimension of F⁴φ^{n−4} is n + 4. A product of n fields has dimension at least n, and each supercharge adds ½. So at most eight supercharges act.
   - With eight, the lowest component is a product of n scalars without derivatives. Eight supercharges reach the top only for half-BPS multiplets. Those are the symmetric traceless products of n scalars. (Quarter-BPS multiplets need 12, others more.)
   - With fewer than eight, the lowest component has dimension above n. A multiplet with so short a top is half-BPS, with dimension equal to its R-charge, which is at most n. So there is none.

   So the vertex is symmetric in all n multiplets, and its coefficient is a symmetric traceless tensor of rank n − 4 under SO(6).

   Vertices with gravity fields: count helicities in the superamplitudes δ⁸(Q)P. A component with Σ|2h| > 8 needs more than four derivatives. So there is no local vertex with four derivatives of the types vvvg, vvgg, vggg and vvvvg, with v a vector multiplet and g gravity (computed in attack98). The pure gravity vertex R² exists.

**2. Back to d dimensions.** Of the six scalars k are scalars in d dimensions, and the other 6 − k are components of the gauge fields. Take two d-dimensional amplitudes with the same poles. Their difference is a local vertex, and gauge invariance allows the gauge fields in it only through field strengths. So its coefficient vanishes unless all its indices are among the k.
   - n = 5: a vector C^â is allowed. The vertex is symmetric in five multiplets.
   - n = 6: a tensor C^{âb̂} with C^{ââ} = 0. *So there is no local vertex F⁴φφ that is a singlet under SO(k).*

**3. The gradient.** The vertex of F⁴ with one more scalar is D_e^âF_abcd plus exchange of massless particles. The couplings of supergravity do not change when all matter fields change sign. The five-point term has five indices of SO(N) and F has four, so there is no such term, for every k. So D_e^âF_abcd is symmetric in e, a, b, c, d by step 1.

**4. The second derivative.** The part of D_e·D_fF_abcd that is symmetric in all six indices has no local vertex by step 2. So it is fixed by exchange. At this order one vertex is F⁴ and the others belong to supergravity, or one is R². The first kind is linear in F and gives γ' δ_{(ef}F_{abcd)} with a number γ'. For d ≥ 5 exchange of the dilaton can also give b δ_{(ef}∂_ΦF_{abcd)}. Traces of F on the right are excluded by the integrability conditions, which set their coefficients to zero (computed in attack98 for five pairs (N,k)). The second kind gives c' δδδ. The constant tensor cδ_{(ab}δ_{cd)} contributes c(6 − k)/4 · 5 δ_{(ab}δ_{cd}δ_{ef)} to the right side and nothing to the left. So for k < 6 a shift of F removes c'.

**5. All numbers.** Write X_{eâ} for D_{eâ} as an operator. On SO(N,k)

   [X_{eâ}, X_{fb̂}] = ¼(δ_{âb̂} J_ef + δ_ef J_{âb̂}),

   where J_ef F_g = δ_fg F_e − δ_eg F_f on each index, and likewise for hatted ones. F has no hatted index, so J_{âb̂}F = 0. Take complex vectors u, v with u·u = 0 and u·v = 1, which exist for N ≥ 2. Write X_u for the contraction, F(u⁴) for F_abcd contracted with u, and G^ĉ = X_u^ĉF(u⁴).
   - By step 4, X_u·X_uF(u⁴) = 0.
   - By step 3, X_u·X_vF(u⁴) = X_u·X_uF(vu³). It is tF(u⁴) + b'∂_ΦF(u⁴) with numbers t and b': step 4 fixes the symmetric part, and commutators the rest. Integrability removes the dilaton term: it gives D(sF + b∂_ΦF) = 0 with a number s (computed in attack98). So the bracket is a constant symmetric tensor c(Φ)δ_{(ab}δ_{cd)}, which goes into c'. Set b' = 0 from here.
   - Act with X_u^ĉ. The X_u commute, since u·u = 0. So tG^ĉ = X_u^âX_u^â X_v^ĉF(u⁴), again by step 3. Move X_v^ĉ to the left, where it acts on zero. The first commutator gives ¼·4 G^ĉ, from J_uv on F(u⁴). The second gives ¼(5 + 1 − k)G^ĉ, from J_uv on the five u in G and from J_{âĉ} on its hatted index. So **t = (10 − k)/4**.
   - D_e·D_fF_abcd is symmetric in f, a, b, c, d, and its part antisymmetric in e, f is (k/8)J_efF. For the general form αδ_{ef}F_abcd + βδ_{(e|(a}F_{bcd)|f)} + γδ_{(ab}F_{cd)ef} this gives α = γ/6 − k/4 and β = 4γ/3 − k. With u and v it gives t = α + β/2 + k/2 = 5γ/6 − k/4. So γ = 3, α = (2 − k)/4, β = 4 − k. ∎

*(The step needs G ≠ 0 for some u. The numbers do not depend on the theory, so one theory with G ≠ 0 fixes them for all.)*

**The source.** For one charged state with charge p, Theorem ZZ allows F_abcd = p_ap_bp_cp_d A + traces, with A a function of x = p̂². X_u·X_uF(u⁴) = 0 reads xA'' + (k/2)A' = 0, so A is a constant times x^{1−k/2}. This is m^{d−8}, the loop of a W boson in d dimensions. So W bosons are the point sources of the equation, as BOUND.md uses. The script inserts this one loop, with its traces, into the full equation. For k = 1, 2, 3 and 5 it holds exactly. For k = 6 it leaves a constant c', the known correction in four dimensions (1702.01926). For k = 4 it leaves a term that depends on the charge but has no singularity. There the loop of a single charge diverges, and only the sum over all charges makes sense.

## What is new and what is not

- The equation is known. [1702.01926](https://arxiv.org/abs/1702.01926) has the first-order constraint from linearised superspace in d = 3, carried over to 4 ≤ d ≤ 7, writes the second equation with constants "fixed by consistency", and checks the string integral.
- [1508.07305](https://arxiv.org/abs/1508.07305) derives the form of the equation from the absence of six-point vertices, for tensor multiplets in six dimensions, and takes the three coefficients from the heterotic string. [1503.02077](https://arxiv.org/abs/1503.02077) has the case without gravity.
- *The numbers without strings are known too.* Section 3.1 of 1702.01926 gets all three from commutators, for 4 ≤ d ≤ 7. Step 1 for one multiplet is section 5.1.2 of [1602.01217](https://arxiv.org/abs/1602.01217). For d = 4 see also [1304.7753](https://arxiv.org/abs/1304.7753).
- Here: d = 8 and 9 are included, with one on-shell argument for all d. Two short searches found no source for this.

## What it does for B3

It gives the equation at regular points. It does not give the covariance of F under Γ, or the statement that only W bosons are singular. The strength and sign of a W boson's source come from the loop of a massive vector multiplet. Near a locus where a W boson is massless, F minus this loop is smooth, because the theory that contains the W boson is regular there.

## Weak points

- Step 1 uses the list of short N = 4 multiplets and their top components ([1602.01217](https://arxiv.org/abs/1602.01217), Table 28, and [1612.00809](https://arxiv.org/abs/1612.00809)). It also uses that every local vertex on shell is such a top component.
- Step 4 lists the exchanges by symmetry. The amplitude itself was not computed.
- Z2: logarithms and loops in d = 4 are not treated.
- N ≥ 2 is needed. The theorems that use the equation have N ≥ 4.
