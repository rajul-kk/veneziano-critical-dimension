# Four-dimensional open-string gluons need closed-string spin-2 exchange of a definite strength

Checks: `tower.py` (state counting, constant), `check.py` (constants with conformal symmetry, tori, numbers), `spin2.py 7 1e-7` (better constant without the form factor, signs exact), `torus.py` (normalisation). Proofs by hand.

**In words.** Take four-dimensional gluons with the open-string trees of the [gluon paper](../paper/main.pdf), string mass M_s = 1/√α' and coupling g. No supersymmetry, no shape of extra dimensions and no gap is assumed. Assume that at one loop two groups of gluons exchange colourless closed strings, with positive strength. The closed-string spin-2 particles lighter than √2 M_s, the graviton included, then have a total strength of at least a fixed number times g⁴/M_s². So either M_s is about 10¹⁶ GeV or more, or there is a massive closed-string spin-2 particle lighter than √2 M_s. These particles come in addition to the open-string resonance with spin 2 at M_s itself, which gluon trees already contain with a larger strength.

## What the gluon trees supply

**Proposition 1.** *Let the gluon trees in D = 4 be A = F(α')A^YM (Theorem 1.2 of the gluon paper gives this from monodromy, planar poles without tachyons, Yang-Mills exchange and growth). The states that appear in repeated factorisation have the generating function*

[∏_{r≥1/2}(1 + q^r) / ∏_{n≥1}(1 − q^n)]² × χ(q), χ(q) = ∏_{r≥3/2}(1 + q^r) / ∏_{n≥2}(1 − q^n),

*restricted to half-integer powers of q (2, 7, 24, 68, … bosons at α'M² = 0, 1, 2, 3).* The first factor is two transverse directions. χ is the vacuum module of an N = 1 superconformal algebra with c = 9.

*Proof.* A = F A^YM are the disk correlators of gluon vertex operators, which contain only the fields X^μ and ψ^μ, μ = 0,…,3. Factorisation gives the space of physical states built from their oscillators, modulo states of zero norm; products of the operators ψ^μ + … and their momenta generate all oscillator states of the right parity. Off special momenta the conditions G_r = L_n = 0 remove one set of oscillators out of four, and the states G_{−1/2}|χ⟩ are physical and null, which gives the factor 1 − q^{1/2}: three sets times (1 − q^{1/2}) equals the product above. The norm is positive for D < 10 by the no-ghost theorem. ∎

`tower.py` builds the states at the first two levels explicitly: 3 and 13 physical ones, of which 2 and 7 have positive norm and none negative. The ranks of multi-gluon residues are 7, 24 and 68 at the first three massive levels, so gluons generate all states there (`../independent/attack118/gen.py`). For all levels this is Proposition 2 of [EXCHANGE.md](EXCHANGE.md). The proof below uses only the exponent 3/8 in Z₀, which follows from the massless gluon and two transverse directions. The value c = 9 = 15 − 6 is inherited from F(α'), the amplitude of the critical superstring.

## Hypotheses for the loop

- **O (open side).** The order-g⁴ amplitude with one gluon pair on each boundary (the coefficient of Tr(T¹T²)Tr(T³T⁴) for general colour labels) is given by unitarity from open strings in the loop. The gluon tower runs in it at least once. Every other tower has four free flat directions and a lowest internal weight h ≥ 0 (no open tachyons), and enters with a non-negative count.
- **E (closed side).** Let Z(t) = Σ e^{−2πt(h − 3/8)} run over the internal states of all boson towers in the loop. A tower whose lightest state is a vector of mass² h/α', or a scalar of mass² (h − ½)/α', contributes the weight h. Then Z(t) = Σ_j B_j e^{−2π(h_j − 3/8)/t} with h_j ≥ 0 and B_j ≥ 0. Each term with h_j < ½ is a physical closed-string exchange with helicity ±2 between gluon pairs of opposite helicity, with residue κ_j²F(h_j)² at mass² 4h_j/α'.

O is an assumption, except for the tower that the gluons generate themselves. E is open-closed duality with positivity for the internal part. It is not a statement about the boson loop alone, which has a closed tachyon that only the fermion loop cancels. Spin 2 follows from helicity ±2 and two vector indices. Both hold for D-branes with four free flat directions times any compact unitary N = 1 superconformal theory with c = 9, chiral projection and no closed tachyon (call this W), where the B_j are sums of squares. They do not cover heterotic strings, strong coupling, strong warping or Ramond-Ramond flux at leading order. Tadpoles are ignored at this order. [EXCHANGE.md](EXCHANGE.md) works out the closed channel of the gluon tower alone. It does not derive E.

By Proposition 1, O and E,

**Z(t) = Z₀(t) + Σ n_i e^{−2πt(h_i − 3/8)}, Z(t) = G²e^{3π/(4t)} + Σ B_j e^{−2π(h_j − 3/8)/t},**

with Z₀(t) = e^{3πt/4}χ(e^{−2πt}), n_i ≥ 0, B_j ≥ 0, h_i, h_j ≥ 0. The term h = 0 is the graviton.

**Newton's constant.** κ² = 8πG_N = 1/M_Pl² = α'g⁴G²/(2π), so M_Pl² = 2πM_s²/(g⁴G²). Here G² is the coefficient B at h = 0. The constant does not depend on the internal theory, for a chirally projected theory without closed tachyon. A D3-brane at a point of a six-torus of volume V fixes it: g² = 4πg_s (generators with trace ½), κ² = ½(2π)⁷α'⁴g_s²/V, G² = (2π²α')³/V. For a massive state let κ_i² = κ²B_i/G² = α'g⁴B_i/(2π).

**Form factor.** On shell, a closed state of weight h couples to two gluons with the extra factor F(h) = Γ(1 − 4h)/Γ(1 − 2h)² (known, Dudas and Mourad). F(0) = 1. At h = ¼ the state is degenerate with an open-string level. F → 0 for h → ½.

## Theorem

*Assume the gluon trees of Proposition 1, O and E. Then*

**κ² + Σ_{0 < m_i < √2 M_s} κ_i² F(h_i)² ≥ c′ g⁴/(2πM_s²), h_i = m_i²/(4M_s²), c′ = 0.0020.**

*The same holds without the factors F² with c = 0.0021. If both channels are also organised by the N = 1 algebra (as under W), the constant without F² can be raised to 0.0043.*

*Proof.* Fix 3/8 < h\* ≤ ½ and δ = h\* − 3/8. Multiply Z by e^{2πδ/t} and differentiate with respect to t.

- *Closed.* The term h gives B(2π(h − h\*)/t²)e^{2π(h\* − h)/t}. It is ≥ 0 for h ≥ h\*, and negative for h < h\*.
- *Open.* e^{2πδ/t}e^{−2πt(h − 3/8)} has logarithmic derivative −2πδ/t² − 2π(h − 3/8) ≤ −2πδ/t² + 3π/4. This is ≤ 0 for t² ≤ 8δ/3.

Equate the two sides, and drop the open terms outside Z₀ and the closed terms with h ≥ h\*. With w(h) = ((h\* − h)/h\*)e^{−2πh/t} this gives

G² + Σ_{h_j < h\*} w(h_j)B_j ≥ c(h\*, t) := (t²/2πh\*)e^{−3π/(4t)}[(2πδ/t²)Z₀(t) − Z₀′(t)].

Since w ≤ 1, h\* = ½ and t = 0.502 give c = 0.0021.

With the form factor take h\* = 0.498, t = ½. We need w ≤ F².
- *0 ≤ h < ¼.* Γ is log-convex, so Γ(1)Γ(1 − 4h) ≥ Γ(1 − 2h)² and F ≥ 1 ≥ w.
- *¼ < h < 0.498.* Put u = 1 − 2h, 0.004 < u < ½. Then |F| = uΓ(1 + 2u)/(2(1 − 2u)Γ(1 + u)²) ≥ u/2, again by log-convexity. And w = ((u − 0.004)/0.996)e^{−2π}e^{2πu} ≤ 0.00188 e^{2πu}(u − 0.004). For all u, u²/4 ≥ 0.004(u − 0.004), as (u − 0.008)² ≥ 0. For u ≤ 0.1 the exponential is at most 1.88, and 0.00188·1.88 < 0.004. For 0.1 ≤ u ≤ 0.18 it is at most 3.1, and 0.0059u ≤ u²/4. For u ≥ 0.18, 0.0436u ≤ u²/4.

So w ≤ F², and c(0.498, ½) = 0.0020. ∎

The constant 0.0043 (`spin2.py`) uses a polynomial of degree 7 times a Gaussian instead of the derivative at one point. Its sign conditions are checked by exact root counting.

## Consequences

- **Either or.** M_s ≥ √(c′/2π) g²M_Pl, or a massive closed-string spin-2 particle lighter than √2 M_s couples to the gluons. With α = g²/4π = 0.022 the first case means M_s ≥ 1.2·10¹⁶ GeV.
- **Mass bound far below the Planck scale.** Under W and without F², the bound on the lightest mass falls with M_s/M_Pl. It is 1.14 M_s for M_s = 10 TeV and 1.15 M_s for 10⁹ GeV. The limit is √5/2 M_s, and this equation alone can't lower it, since a continuum starting there solves it with G = 0.
- **Orientifolds.** For a brane distinct from its image the bound is the same with physical states only: use the brane plus its image, where the vacuum appears twice, B of invariant states gets a factor 4, and halving the volume doubles κ². For a brane equal to its image it is twice as strong.
- **SU(3).** Two gluon pairs without common colour need SU(4). For SU(3) the statement is about the residues at the closed-string poles, which are still defined.

## What is not claimed

- No lower bound on gravity alone. With large extra dimensions the graviton is as weak as one likes, and its Kaluza-Klein partners supply the strength.
- No bound on a cross-section. The residues are of relative order g² compared with the string trees.
- The numbers assume that the couplings run without new particles up to M_s.
- E and O are assumptions. This is not a derivation of gravity from gluon trees alone.

## Tests

- Tori: the smallest sum over 60 random tori is 4.3 (bound 0.002), and 1 at the self-dual point.
- Nine compact Gepner models, including the quintic: 0.48 to 2.2. So the bound is about a hundred times below known examples.
- A linear-dilaton throat has G = 0 and a spin-2 continuum from M_s with strength 2.7, which satisfies the bound.

## What is known

The no-ghost count is due to Brower, Goddard and Thorn. The weight 5/16 is the N = 1 form of the threshold (c − 1)/12 below. Related worldsheet arguments for light towers: [2405.03683](https://arxiv.org/abs/2405.03683), [2603.11157](https://arxiv.org/abs/2603.11157) (abstracts read only).

Friedan, Konechny and Schmidt-Colinet ([1206.5395](https://arxiv.org/abs/1206.5395)) bound the boundary entropy from below if the bulk gap exceeds (c − 1)/12; [1305.2122](https://arxiv.org/abs/1305.2122) and Collier, Mazáč and Wang ([2112.00750](https://arxiv.org/abs/2112.00750)) sharpen this with linear programs and discuss brane tensions. The form factor is in Dudas and Mourad ([hep-th/9911019](https://arxiv.org/abs/hep-th/9911019)). Light Kaluza-Klein gravitons at a low string scale are standard. The universal open states made by gluons are known at low levels from LHC string phenomenology. Not found in short searches: the use of the gluon trees to supply the vacuum module, the bound on the sum of light states without a gap, and the statement in terms of g, M_s and M_Pl.
