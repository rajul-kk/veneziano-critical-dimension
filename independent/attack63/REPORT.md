# Referee report on `desitter/GRAVITY.md` (Theorem G)

## Verdict

**Theorem G (D = 4) stands.** I found no fatal error. One proof step is wrong as written (one-line repair), and several statements need changing.

Three things change how it should be presented:

1. **It is elementary.** Conformal gravity and so(4,2) are not needed. On transverse-traceless (TT) modes the cubic Einstein vertex is
   (overlap on S³) × (one time integral), and the integral is zero by closing a contour (section A).
2. **It is not special to Einstein gravity.** The Weyl³ vertex, which is not conformally invariant, also gives zero. In D = 4 there are only three
   de Sitter invariant cubic graviton structures (1104.2846), and all three give zero.
3. **The ODE table is not evidence about gravity.** It gives the same ε³ law for any coefficient of the cubic potential.

| # | Finding | Severity |
|---|---|---|
| 1 | Step 4: the energy argument for ξ = 0 fails when a boost lowers energy 2 to 1 | must fix |
| 2 | Sign of E: "taken with the future normal at both ends" does not produce the stated minus sign | must fix |
| 3 | The homogeneous checks cannot see the cubic Einstein vertex | must fix |
| 4 | The mechanism is presented as conformal invariance; there is a simpler and wider reason | must fix |
| 5 | No prior work is cited; the gluon analogue was published in 2026 | must fix |
| 6 | Three-graviton amplitude: undefined, and in conflict with the charge constraints if read as a physical S-matrix | must fix |
| 7 | "Tends to (8.26, −11.70, 3.44)" and "(80, −11, −69)" are values at ε = 0.01, not limits | minor |
| 8 | Step 2 rests on an unreferenced [L]; no word on zero modes or holonomy | minor (true) |
| 9 | Constraints paragraph: right conclusion, incomplete reason | minor |
| 10 | Step 6 is longer than needed; the "constant" is not needed | minor |
| 11 | Even D ≥ 6: the stated condition can be replaced by a proof; odd D has a partial explanation | minor (improvement) |
| 12 | The scalar control is not a gravity-like control | minor |

## A. The elementary proof (attack points 5 and 7)

Write g = cos⁻²t [−dt² + ĝ exp(γ)] with γ TT to first order.

- *Vertex.* At first order N = 1 and N_i = 0. Since det exp(γ) = 1 and tr(γ̇²) has no cubic correction, the only cubic term is √ĝ R[ĝ exp γ]. So the cubic action is
  G(1,2,3) · J, with J = f.p. ∫ cos⁻²t u₁u₂u₃ dt over (−π/2, π/2).
- *Modes.* u_L = (n−1)e^{i(n+1)t} + (n+1)e^{i(n−1)t}, n = L+1 ≥ 3. So u_L has frequencies L and L+2, and u_L(t+π) = (−1)^L u_L(t).
  This is the first-order antipodal law.
- *No logarithm.* Near t = π/2, u = const·(1 + O(τ²)), so the double pole has no residue.
- *Contour.* G ≠ 0 needs L₁+L₂+L₃ even, so the integrand is π-periodic. For signs (+,+,−) its lowest frequency is
  L₁ + L₂ − (L₃+2) + 2 = L₁+L₂−L₃. If this is positive, pushing t → t + i∞ gives J = 0. The case (+,+,+) is the same.
- *Selection rule.* TT harmonics have SU(2)×SU(2) spins ((L±2)/2, (L∓2)/2). Adding spins gives L₃ ≤ L₁+L₂−2 for every helicity choice. ∎

Among three legs, two always have the same frequency sign, and that is all the contour needs. At four legs (+,+,−,−) it fails, which is why
scattering can start at third order.

*From J = 0 to Theorem G.* The TT part f of h₂ obeys f'' + 2 tan t f' + L(L+2) f = (overlap)·u₁u₂. J = 0 says f has the same antipodal law as the first-order modes. The
other parts of h₂ at I^± are a diffeomorphism plus a rescaling (York splitting), and the non-TT part of E₂ is fixed by the first-order data.

Checks:

| Check | Result | Script |
|---|---|---|
| J in exact rational arithmetic, D = 4, 2 ≤ L ≤ 24 | 0 in all 4118 cases with L₁+L₂ > L₃ (signed); no log term; non-zero at equality, e.g. J(2,2,−4) = 8π/3 (lowest coefficient of u set to 1) | `time_integral.py 4 24` |
| Same, D = 6 (L ≤ 14) and D = 8 (L ≤ 10) | 0 in all 833 and 310 cases | `time_integral.py 6 14`, `8 10` |
| G is not zero for inhomogeneous modes | \|G\| = 0.14 (2,2,2), 0.023 (3,3,2), 0.0095 (4,3,3), 0.0015 (5,4,3), 8e-5 (4,5,3 mixed helicity) | `vertex_s3.py einstein` |

Is SO(4,1) alone enough? No. The three-graviton wavefunction coefficient is a non-zero SO(4,1)-invariant trilinear form on the same
representations. The extra input is the frequency (Euclidean regularity) condition.

## B. Findings

**1. Step 4, "Such a ξ has energy 0 or ±1, but the vectors have energy |ω| ≥ 2, so ξ = 0".** *Must fix.*
The relevant vector is Jh, not h. If h has energy 2 and J is a lowering boost, the gauge term has energy 1, where conformal Killing fields exist. So the argument
does not exclude ξ ≠ 0, and T does not vanish on such terms: T(L_X g₀, h, h) with ξ ≠ 0 is the quadratic charge of ξ.
*Repair:* compare SO(4) types. J ⊗ h lies in (½,½)⊗(2,0) = (5/2,½)+(3/2,½) (or its mirror image), while ξ at energy ±1 is (½,½). There is no overlap, so ξ = 0.
Equivalently, the extension of V by the 15-dimensional algebra splits.

**2. Sign of E.** *Must fix.* The electric part C(·,n,·,n) is quadratic in n, so the choice of normal has no effect. The minus sign comes from dividing Weyl by the
defining function taken positive inside. If E is instead the canonical momentum (the finite part of the extrinsic curvature with future normal), which is linear in n, the law is
π₊ = **+**A*π₋. From l = h₀ + c e^{−2|T|} + e± e^{−3|T|}: E± ∝ e± and π± ∝ ∓3e±, so E₊ = −E₋ is the same as π₊ = π₋.
*Repair:* define E = Ω⁻¹Weyl(n,n) with Ω > 0 inside, and add the momentum form. The second form says that in canonical variables the map is the antipodal map, as a symplectic map
must be; (𝔥,E) → (𝔥,−E) alone looks antisymplectic.

**3. "Checks" table.** *Must fix.* All rows in D = 4, 8, 12 use L = 2 modes only (`ricci_check.py` confirms this for the squashed spheres), so they test the single number J(2,2,2) = 0. I replaced the cubic term of the Bianchi IX
potential by a wrong one (coefficient changed by +10 and by −30): the second-order mismatch is still zero (`ode_controls.py`). The table would
pass with the wrong theory of gravity.
*Repair:* say so, and add the inhomogeneous checks of section C.

**4. Mechanism.** *Must fix.* Conformal invariance is sufficient, not necessary. For Weyl³ the vertex is ∫cos⁵t e^{iKt} dt times a spin overlap, with K = n₁+n₂−n₃. The overlap needs
K ≥ 7, and the integral vanishes for odd |K| > 5. `vertex_s3.py w3`: all 10 non-zero overlaps found (L ≤ 6) have K ≥ 7 and time integral below 4e-16.
*Repair:* lead with section A and keep Bach as a second proof. The stronger statement, "no local de Sitter invariant pure-metric theory, treated
perturbatively, scatters at second order in D = 4", follows from A, the Weyl³ computation and the classification in 1104.2846.

**5. Missing prior work.** *Must fix.* See section E. At least 2604.24844, 2612.27378, 2402.05999 and 1307.5043 must be cited.

**6. "Tree-level three-graviton amplitudes from I⁻ to I⁺ vanish, for every choice of in and out".** *Must fix.* (a) No definition is given. (b) On closed slices the ten quadratic
de Sitter charges must vanish, so one- and two-graviton Fock states are in general not allowed states of the constrained theory.
*Repair:* "the cubic term of the generating function of the classical scattering map vanishes; equivalently the tree three-graviton overlap in
Bunch-Davies modes, before imposing the quadratic constraints". Note also that with these modes the statement is just G·J = 0.

**7. Third-order numbers.** *Minor.* My own code (Milnor's formula, extrapolated in ε): (𝔥₊−𝔥₋)/ε³ → (8.18, −11.75, 3.58) and (E₊+E₋)/ε³ → (82.8, −13.8, −69.0). The document gives the ε = 0.01 values;
the second E entry is off by 20%. *Repair:* label them "at ε = 0.01" or quote the limits.

**8. Step 2, linearised Bach solutions.** *Minor: the statement is true, but unreferenced.* What I verified:
- *Spectrum.* The quadratic Weyl action on R×S³ is c(ω²−L²)(ω²−(L+2)²) for TT modes (L = 2, 3) and c(ω²−(L+1)²) for vector modes (L = 2, 3), both helicities, to 1e-13
  (`vertex_s3.py quad..`). For vector L = 1 it is identically zero (pure gauge). All frequencies are distinct and non-zero, so there are no Jordan blocks and no zero modes.
- *Irreducibility.* With M₀..M₄ the generalised Verma modules of the adjoint block, the Kazhdan-Lusztig rule for Gr(2,4) gives M(2;2,0) composition factors
  L(2;2,0) and L(4;1,1) only. So Weyl tensors modulo the Bach equation form an irreducible module.
- *Z on metrics.* H¹ and H² of R×S³ with coefficients in the conformal algebra vanish, so metric classes and Weyl tensors correspond one to one, and Z = +1 on both.
- *Z-invariant representative.* It always exists: X∘Z − X = Y is solvable because Z acts freely and properly. On the quotient there are 15 extra flat holonomy classes. They are
  why finding 1 matters, and they should be mentioned.

**9. Constraints.** *Minor.* The conclusion is right, but the reason to give is that h₂ exists by hypothesis (it is the second derivative of the given family), and that κ is tested against c
through T, which is defined on all of V. A consistency point worth adding: conformal gravity has 15 charges and Einstein gravity 10. The cylinder energy vanishes identically on
Einstein modes: with Wronskian weights ±8n(n±1), it is 8n[(n+1)²(n−1)² − (n−1)²(n+1)²] = 0. So that extra charge adds no condition.

**10. Step 6.** *Minor.* Correct. In TT gauge the scale is σ = cos t with no first-order change, so s₁ = 0 needs no representation theory. Both σ_ε and −Z*σ_ε have the same Λ, so s₂ is orthogonal to σ₀
and a conformal isometry alone removes it; no constant is needed.

**11. Other dimensions.** *Improvement.*
- *Even D.* Section A works with cos^{2−D}t, frequencies L..L+D−2 and L₃ ≤ L₁+L₂. The new case L₃ = L₁+L₂ has J ≠ 0, so G must vanish. It does: G is the coefficient of r^{L₃} log r in a second-order Ricci-flat
  expansion about a point of flat R^D, and formal power-series solutions exist (Gasqui 1982, cited from memory). Direct check for L = 2,2 → 4 in D = 5 and 6: a
  polynomial solution exists to 4e-15, while a source violating the Bianchi identity fails at 7e-2 (`formal_solvability.py`). This replaces the unproved irreducibility
  condition. I regard it as a proof outline that should be written out.
- *Odd D.* Let o_L be the mode vanishing at both ends and e_L the other one. Parity in t removes ooo and oee. The rest, ∫cos^{2−D} o₁o₂e₃ dt, is zero for every real D tried (4, 5, 5.7, 7, 9, 11; 15 level triples each; below 1e-12
  relative, `odd_dimension.py`). For L = 2,2,2 it is a telescoping sum, zero for all D. That is why the ODE gives ε³ for formal odd D. It covers the boundary **shape** only; the E part in odd D has logarithms and is open.
- For D ≥ 6 cite 2108.08085, which says earlier proofs of well-posedness of the obstruction equation have gaps.

**12. Controls.** *Minor.* A conformally coupled scalar with a cubic term is far from gravity. Better controls, all with a genuine second-order mismatch (`ode_controls.py`): the same universe
with dust ρ = ε/a³ (0.25 ε²), with radiation ρ = ε/a⁴ (0.30 ε²), or with a cubic term of weight a⁻⁴ (0.07 ε²) or a⁰ (0.03 ε²). Radiation fails although it is conformal, because it changes the conformal time between I⁻ and I⁺.

## C. Independent inhomogeneous tests (attack point 5)

1. **Cubic conformal-gravity vertex** (`vertex_s3.py bach0/3 5`, `1/3`, `2/3`). 27 resonant triples E₃ = E₁+E₂ allowed by spin, levels up to 5, tensor and vector modes, both helicities; 26 of them beyond
   the homogeneous sector. On shell |T| ≤ 6e-14; the same modes with shifted frequencies give 1.3 to 120. This is a direct test of step 5.
2. **Exact solutions** (`exact_solution.py`). The Plebański-Carter metrics with P = (B²−p²)(p²−A²)+2np, Q = −(q²+A²)(q²+B²)−2mq, time q ∈ R, are vacuum solutions on R×S³ near de Sitter for small m, n
   (Ric = 3g to 1e-38, Q has no real root). For A ≠ B, n ≠ 0 the boundary metric dp²/P + P dσ² + (dτ−p²dσ)² is not homogeneous. It is the same at both ends, and |q|³E is (m, m, −2m) at one end and the exact negative at the other.
   So this family has **no scattering at any order**. It contains the two-equal-axes case of the document.

## D. What I tried to break and could not

- Steps 1, 3 and 5: Green's identity, symmetry of T, non-degeneracy of Ω (distinct non-zero frequencies), the "energies ≥ 4" argument. Fixing a K-finite c, T(h,h,c) is a convergent sum for smooth h, so density is fine.
- Triviality. The statement is not empty: TT data modulo diffeomorphisms are infinite-dimensional, and the dust and radiation controls violate it. Time reversal only relates one solution to another. The second-order diffeomorphism is
  legitimate, because it cannot change the TT part of 𝔥₂ or E₂.
- The script: extraction of 𝔥 and E, and the squashed-sphere Ricci formula, which satisfies the variational identity on S⁷, S¹¹, S¹⁵ to 3e-12 (`ricci_check.py`). The Taub-NUT-de Sitter claim is right.
- Third order is not zero.

## E. Novelty

I did not find Theorem G or its amplitude form stated anywhere. Full texts were only partly read, so absence is not proved.

| Work | What it has | Distance |
|---|---|---|
| 2604.24844, 2612.27378 | All tree three-gluon amplitudes in global dS4 vanish, by the same argument: signed frequency plus spin triangle rule; F³ is also treated. Suggests SO(1,4) as the reason | **very close**: the gluon version of the amplitude statement |
| 2402.05999, Sec. 2.3 | In-out contact integrals over both Poincaré patches vanish by closing the contour, for any spin, if infrared finite and k_T ≠ 0 | **close**: flat-slicing form of section A, not applied to gravitons |
| 1307.5043 | Tree amplitudes "from past infinity to future infinity" in dS via conformal gravity; MHV formulas | close in method; no three-point vanishing found |
| 1105.5632 | Einstein from conformal gravity at tree level (wavefunction) | the method's origin |
| 1104.2846 | The three cubic graviton structures in dS4 | gives the extension in finding 4 |
| Baez 1989-90 (Yang-Mills, φ⁴) | Scattering as the action of the central element of the universal cover of SO(2,4) (seen only in search summaries) | the Z method for conformal field theories |
| 1406.3291 | Antipodally symmetric fields on elliptic dS4, including gravitons; a perturbative initial value problem for gravity | related, different question |
| 2410.01558 | Constructs the scattering map I⁻→I⁺ for even spatial dimension; Lipschitz at de Sitter | no expansion of the map found in the parts read |
| 2108.08085, 2605.03481, 2311.02739 | Stability, boundary expansion, data at infinity | existence only |
| Zollfrei metrics (Guillemin; 1302.2496), cyclic cosmology (2201.10875) | Closed null geodesics; Bach equation used for matching aeons | no overlap found |

## F. Significance: 4 / 10

It is a clean and correct statement that seems not to have been written down, and the classical form (boundary data, exact family) is attractive. Against it: the proof is a few lines, the gluon case is published, and the statement concerns a
quantity no observer can measure.

What would raise it:
- **5-6:** a closed formula for the third-order map (the tree four-graviton amplitude in global dS4) and its symmetry.
- **5:** the general theorem: any local de Sitter invariant metric theory, all even D, with section A written out in full.
- **6-7:** a classification of solutions with no scattering at any order, starting from the family in C2.

## Scripts

All in this folder; run with `python -X utf8`. Each takes under 40 s.

`time_integral.py D Lmax` · `vertex_s3.py quadT2|quadT3|quadV1|quadV2|quadV3|bach0/3 5|bach1/3 5|bach2/3 5|einstein|w3` · `ode_controls.py` · `odd_dimension.py D ...` ·
`exact_solution.py` · `formal_solvability.py quad D` · `ricci_check.py`
