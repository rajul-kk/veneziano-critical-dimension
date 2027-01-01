# No gravitational scattering at second order across de Sitter space

Check: `python -X utf8 gravity_check.py` (seconds). Referee's report and scripts: `independent/attack63`. **[P]** proved here, **[C]** computed, **[L]** literature.

## Statement

A vacuum solution with Λ > 0 close to global de Sitter has smooth conformal boundaries I⁻ and I⁺, both 3-spheres (Friedrich 1986) **[L]**. On each it leaves a conformal class 𝔥 and a trace-free, divergence-free tensor
E = Ω⁻¹ C(n,·,n,·), with Ω > 0 inside. A is the antipodal map of S³.

**Theorem G [P, D = 4].** For a smooth family g_ε of such solutions with g₀ = de Sitter, up to a diffeomorphism of S³,

  **𝔥₊ = A*𝔥₋ + O(ε³),  E₊ = −A*E₋ + O(ε³).**

(The sign is due to dividing by Ω. The canonical momentum, taken with the future normal at both ends, obeys π₊ = +A*π₋.) So the infinite future is the antipodal copy of the infinite past through second order.
Scattering starts at third order, where it is not zero **[C]**.

*Amplitude form.* The cubic term of the generating function of the scattering map vanishes; equivalently, so does the tree three-graviton overlap between Bunch-Davies modes at I⁻ and I⁺, before imposing the
quadratic constraints of a closed universe.

## Proof 1: one contour (found by the referee, checked here)

Write g = cos⁻²t[−dt² + ĝe^γ], γ transverse-traceless (TT) at first order.

1. *Modes.* For the TT harmonic of level L ≥ 2 the positive-frequency solution is u_L = L e^{i(L+2)t} + (L+2)e^{iLt}. Hence u_L(t+π) = (−1)^L u_L(t), and the harmonic has antipodal parity (−1)^L: the first-order law.
2. *Vertex.* Since det e^γ = 1 and tr γ̇² has no cubic correction, the cubic action is G·J: a spatial overlap G times J = f.p.∫cos⁻²t u₁u₂u₃ dt over (−π/2, π/2), with conjugates for negative frequency.
3. *Pole.* Near t = ±π/2, u = const(1+O(τ²)), so the double pole has no residue. If G ≠ 0 then L₁+L₂+L₃ is even and the integrand is π-periodic.
4. *Selection rule.* The spins are ((L±2)/2, (L∓2)/2). If G ≠ 0, adding them gives L₃ ≤ L₁+L₂−2.
5. *Contour.* Of three frequencies two have the same sign. For (+,+,−) the lowest frequency in the integrand, counting cos⁻²t = 4e^{2it}/(1+e^{2it})², is L₁+L₂−L₃ > 0; for (+,+,+) it is larger. Move t to t+i∞: J = 0.
6. *Conclusion.* J = 0 says that the TT part of h₂ obeys the same antipodal law as h₁. The rest of h₂ at I^± is a diffeomorphism and a rescaling, and the non-TT part of E₂ is fixed by first-order data. ∎

With four legs (+,+,−,−) step 5 fails, which is why third order is not zero.

**How general.** Step 5 uses frequencies, not Einstein's equations. The Weyl³ vertex, which is not conformally invariant, gives zero too **[C, `attack63`]**. With the classification of de Sitter invariant cubic graviton structures
([1104.2846](https://arxiv.org/abs/1104.2846)) this suggests that no local pure-metric theory scatters at second order in D = 4.

## Proof 2: conformal symmetry

Einstein metrics are Bach-flat, and the Bach equation is conformally invariant on the cylinder. Its linear solutions modulo gauge are V = V⁺⊕V⁻, V⁺ = D(2;2,0)⊕D(2;0,2), and the central element Z = (t+π, A) acts on V as 1. The second-order
mismatch κ is given by Ω(κ,c) ∝ T(h₁,h₁,c), T the third variation of ∫|Weyl|² on the closed manifold (R×S³)/Z. T is so(4,2)-invariant. (The possible obstruction is a conformal Killing field of energy ±1, spins (½,½); a boost of the lowest states
has spins (5/2,½) or (3/2,½), so it is absent.) Energy conservation leaves Sym²V⁺ → V⁺, whose image has energies ≥ 4, while V⁺ is irreducible with lowest energy 2. So T = 0. The quadratic constraints do not matter: h₂ exists by hypothesis and T is defined on all of V.

## Solutions that never scatter

The Plebański-Carter metrics, with S = p²+q², P = (B²−p²)(p²−A²)+2np, Q = −(q²+A²)(q²+B²)−2mq (here A, B are constants),

  ds² = S dp²/P + S dq²/Q + (P/S)(dτ+q²dσ)² − (Q/S)(dτ−p²dσ)²,

solve Ric = 3g (checked symbolically at a point) and for small m, n are global, inhomogeneous and near de Sitter. The boundary metric dp²/P + P dσ² + (dτ−p²dσ)² is the same at q = ±∞ and E changes sign: no scattering at any order.
Taub-NUT-de Sitter is the case with two equal axes; for it Anderson already noted that there is no scattering ([hep-th/0407087](https://arxiv.org/abs/hep-th/0407087), Example 4.1). Algebraically special universes never scatter, but they are not the only ones: see [NOSCATTER.md](NOSCATTER.md).

## Checks [C]

| Test | Result |
|---|---|
| J for all allowed levels up to L₁, L₂ = 8 | zero in 212 cases; not zero at the excluded edge L₃ = L₁+L₂. The referee has 4118 in exact arithmetic |
| Cubic conformal-gravity vertex, 27 resonant triples, 26 inhomogeneous (`attack63`) | zero to 6e-14 |
| D = 4 Bianchi IX, three unequal axes | mismatch ∝ ε³; limits (8.18, −11.75, 3.58) for 𝔥 and (82.8, −13.8, −69.0) for E |
| D = 8, 12, squashed S⁷, S¹¹ (𝔥 only) | mismatch ∝ ε³ |
| Control: dust ε/a³ | conformal time between I⁻ and I⁺ changes by 2ε, so the law fails |

The homogeneous rows probe only J(2,2,2) = 0. They would also pass with a wrong cubic potential, so they test the mechanism and the third order, not Einstein's vertex.

## Other dimensions

Even D ≥ 6: Proof 1 works except at L₃ = L₁+L₂, where G must vanish; the referee outlines a proof, not written out. Odd D: the 𝔥 part holds numerically in the time integrals; the E part has logarithms and is open.

## Prior work

| Work | What it has |
|---|---|
| Taylor-Zhu [2604.24844](https://arxiv.org/abs/2604.24844), [2612.27378](https://arxiv.org/abs/2612.27378) | the same for three gluons, by signed frequency and spin addition |
| [2402.05999](https://arxiv.org/abs/2402.05999) | in-out contact integrals over both Poincaré patches vanish by closing the contour |
| [1307.5043](https://arxiv.org/abs/1307.5043), [1105.5632](https://arxiv.org/abs/1105.5632) | de Sitter gravity amplitudes and wavefunctions from conformal gravity |
| Anderson [hep-th/0407087](https://arxiv.org/abs/hep-th/0407087) | defines the scattering map; no scattering for Taub-NUT-de Sitter; its linearisation is an isomorphism |
| [2410.01558](https://arxiv.org/abs/2410.01558) | the nonlinear scattering map for even spatial dimension; no expansion found |

We did not find the graviton statement, or the classical form, stated. Absence is not proved. An observer in de Sitter cannot see both I⁻ and I⁺.
