# Scattering in global de Sitter space and the dilatation operator

Checks: `python -X utf8 dscheck.py` (about 6 s). Labels: **[P]** proved here, **[C]** checked by computer in the stated
range, **[L]** from the literature.

## 1. Setting

Global dS4 is ds² = cos⁻²t (−dt² + dΩ₃²), −π/2 < t < π/2: a slab of the Einstein cylinder R×S³ of time length exactly π.
Following Taylor and Zhu ([2411.02504](https://arxiv.org/abs/2411.02504), [2604.24844](https://arxiv.org/abs/2604.24844),
[2612.27378](https://arxiv.org/abs/2612.27378)), S is Dyson's operator on the slab, in the basis of free cylinder modes:

  S = e^{iπD₀/2} e^{−iπD} e^{iπD₀/2},  D = D₀ + gV₁ + g²V₂ + …

D is the cylinder Hamiltonian (vacuum energy removed), i.e. the dilatation operator; D₀ is its free part. Interactions do
not switch off at t = ±π/2, and we adopt the slab formula of 2612.27378 as the definition; so using free modes there is a definition, theirs, not a derived asymptotic condition.

**Scope.** (A) A conformal gauge theory such as N=4 SYM, order by order in g, on colour singlets. Here only the conjugacy class (the
eigenphases) is claimed: matrix elements between free modes diverge at the sharp time ends (in φ⁴ the vacuum element grows as Λ³).
(B) Tree level of any classically conformal 4D theory, including pure Yang-Mills: operators are polynomials in modes,
products are kept to one contraction per extra vertex. Loops in pure Yang-Mills are not covered, because β ≠ 0.

## 2. The theorem

**Lemma 1 [P].** Let A be the antipodal map of S³. On free fields e^{−iπD₀}A is an internal symmetry: gauge field → itself,
conformally coupled scalar → −itself, left-handed Weyl fermion → ±i times itself. It commutes with D.

*Proof.* A one-particle state of helicity h and energy ω has spins j+j' = ω−1, j−j' = h, and A acts as (−1)^{2j}. So e^{iπω}(−1)^{2j}
= e^{iπ(2ω−1+h)} = −e^{−iπh}, using 2ω ≡ 2h mod 2. This does not depend on ω, so it acts on the fields at one time by
the stated constants. Every term of a classically conformal Lagrangian is invariant: F², φ⁴, |Dφ|², ψ̄Dψ, and φψψ
((−1)(±i)² = 1). A cubic scalar term, which is not classically conformal, is not. In N=4 this is the centre of SU(4)_R, so
it has no anomaly; in other gauge theories the statement is perturbative, since this Z₄ can be anomalous. D commutes with A, hence with e^{−iπD₀}. ∎

**Theorem 2 [P].** Write D = U(D₀+Γ)U⁻¹ in perturbation theory, with [Γ, D₀] = 0 and U built from D₀ and the V's. Then

  **S = W e^{−iπΓ} W⁻¹,  W = e^{−iπD₀/2} U e^{iπD₀/2}.**

The eigenphases of S are −π times the anomalous dimensions.

*Proof.* By Lemma 1, e^{iπD₀} commutes with every V, so with U and Γ. Then e^{−iπD} = U e^{−iπD₀}e^{−iπΓ}U⁻¹ = e^{−iπD₀}U e^{−iπΓ}U⁻¹,
and S = e^{−iπD₀/2} U e^{−iπΓ} U⁻¹ e^{iπD₀/2} = W e^{−iπΓ} W⁻¹. ∎

**What is old.** e^{−iπD}A is, up to convention, the generator 𝒯 of the centre of the universal cover of the conformal
group. That it acts on each conformal family by the phase e^{±iπ(Δ+J)} is textbook (Lüscher-Mack 1975; Kravchuk and
Simmons-Duffin, [1805.00098](https://arxiv.org/abs/1805.00098), Sec. 2). Closest prior work:

| Source | What it has |
|---|---|
| Caron-Huot, Wilhelm [1607.06448](https://arxiv.org/abs/1607.06448) | flat space: the dilatation operator is minus the phase of the S-matrix, over π |
| Segal (PNAS, 1980s; seen only in a search summary) | the generator of the centre of the conformal group acts as the scattering transformation, including for classical Yang-Mills |
| Baez, Segal, Zhou 1990; Baez 1991 | rigorous scattering for classical φ⁴ and Yang-Mills in flat space, using the Einstein cylinder |
| Zwiebel [1111.0083](https://arxiv.org/abs/1111.0083) | flat space, N=4: the tree four-particle amplitude as an operator is the one-loop dilatation operator |
| Beisert, Ferretti, Heise, Zarembo [hep-th/0412029](https://arxiv.org/abs/hep-th/0412029) | all two-gluon energies in the table of Formula 5 |
| Kim, Klose, Plefka [hep-th/0306054](https://arxiv.org/abs/hep-th/0306054) | N=4 on S³ reduced to lowest modes gives one-loop anomalous dimensions |
| Farren et al. [2603.08794](https://arxiv.org/abs/2603.08794) | Poincaré-patch wavefunction: a phase fixed by scale dependence |
| Taylor, Zhu [2612.27378](https://arxiv.org/abs/2612.27378) | equivalence with the cylinder; conformal Ward identities; three-gluon vanishing by spin addition |

What we did not find stated is that the global de Sitter S-matrix is conjugate to e^{−iπΓ}.

## 3. Consequences

**Corollary 3 [P] (order g).** All three-point amplitudes vanish. D₀ changes by an even integer ΔE; if ΔE ≠ 0 the time integral
2 sin(πΔE/2)/ΔE is 0. If ΔE = 0, a 1→2 element needs ω₁ = ω₂+ω₃, but spin addition gives ω₁−1 ≤ ω₂+ω₃−2 for bosons and
for fermion pairs alike. (2612.27378 has this argument for gluons; the extension to scalars and fermions is ours.)

**Corollary 4 [P] (order g²).** Since Γ₁ = 0, S = 1 − iπg²Γ₂ + O(g³), and Γ₂ conserves D₀. On colour singlets, with the one-loop one-body part included, Γ₂ commutes
with the free conformal group and is the one-loop dilatation operator. The tree amplitude alone is its two-body part. It does *not* commute with the free group: the terms c(k) below
break it (in Coulomb gauge the generators close only up to the colour charge). So the tree amplitude equals the one-loop dilatation operator up to one-body terms.

**Formula 5 (all four-gluon amplitudes).** For a pair of gluons,

  Γ₂ = −(1/4π²) T₁·T₂ [ E + c(k₁) + c(k₂) ],  c(k) = −H_k + 1/4 + 1/(2k),  tr T^aT^b = δ^{ab}/2,

where H_n = 1 + … + 1/n and E is

| pair | conformal family | E |
|---|---|---|
| equal helicity | D(4;0,r), r = 0,1,2 | 2H_r |
| equal helicity | D(4+n; n/2, 2+n/2), n ≥ 1 | 2H_{n+2} |
| opposite helicity | D(4+n; 1+n/2, 1+n/2), n ≥ 0 | H_n + H_{n+4} + P_c·(−1)^{n+1} 6/[(n+1)(n+2)(n+3)(n+4)], P_c exchanging the two colours |

- *Equal helicity.* Taylor-Zhu's published kernel, with its one-body terms c(k) removed, has exactly these eigenvalues with
  exactly these multiplicities in all 100 non-empty blocks with total energy 4 to 11 **[C]**. They are the eigenvalues of
  Beisert's harmonic action ([hep-th/0307015](https://arxiv.org/abs/hep-th/0307015)) **[L]**.
- *Opposite helicity.* Taylor-Zhu say these "have less compact expressions" and do not give them. The energies are known (hep-th/0412029); their use here, with the same c(k), was
  confirmed from the Yang-Mills Hamiltonian on S³ at total energy 4 to 7 (`independent/attack62`) **[C]**.
- *Normalisation and c(k)* were tested independently for k = 2 from the SU(2)-invariant reduction of Yang-Mills on S³
  with all nine modes X_ia(t): the energies and multiplicities of the 45 two-gluon states (all five Bose-allowed
  spin/colour channels, SU(2)) agree **[C]**.
- *Prediction.* In N=4 the c(k) must cancel against the gluon self-energy on S³, which must be (g²N/4π²)(H_k − 1/4 − 1/(2k)) in their gauge.

**Relations between orderings.** Label equal-helicity families by m = r or m = n+2, so E = 2H_m. Exchanging the gluons gives (−1)^m. Up to one-body terms the three orderings are E, (−1)^m E and
−(1+(−1)^m)E, and A(1324) vanishes for odd m. Taylor-Zhu already give a BCJ-like relation, so there is no new relation here.

**Remark 6 [conditional] (N=4 SYM).** Given the conjectured planar spectrum, the planar de Sitter eigenphases are −π times that spectrum. For pure Yang-Mills, the equal-helicity kernel is the two-body part of an integrable
one-loop chain (hep-th/0412029). This supports the suggestion at the end of 2612.27378 of a link with integrable systems.

## 4. Five gluons: cylinder energy is not conserved at tree level

**Theorem 7 [P].** Since Γ₁ = 0, S₃ = −iπ(Γ₃ + [W₁, Γ₂]), where ⟨f|W₁|i⟩ = −(−1)^{ΔE/2}⟨f|V₁|i⟩/ΔE for ΔE ≠ 0. The first term conserves D₀ (it is the
length-changing part of the dilatation operator); the second only connects states of *different* cylinder energy, and it is
not zero:

Take SU(2) fields A = x_i(t) e_i T_i on S³ (e_i the left-invariant frame). This is a consistent truncation, and Gauss's law holds identically:

  H = ½Σp_i² + ½Σ(2x_i + g'x_jx_k)²,  g' = g/√(2π²).

All quanta have k = 2 and the same helicity; here Γ₃ = 0, because an odd change of particle number changes D₀. The 2→3 part of [W₁, Γ₂] is

  (3/8)[a₁a₂b₃³ + ½a₁a₂b₃(b₁²+b₂²) − ½a₁²b₁b₂b₃ + cyclic],  b = a†, ΔE = +2.

Independent test **[C]**: solving the classical equations across de Sitter, the change of free energy between the two ends
is −1.1481 g'³ for sample data; −iπ{H₀,[W₁,Γ₂]} gives −1.1480. The g' and g'² parts vanish, as they must.

On normalised SU(2) singlets exact evolution gives ⟨3|S|2⟩ = 6.1222i g'³ against 6.1216i from the formula (`independent/attack62`) **[C]**. Between eigenstates of Γ₂ with ΔE ≠ 0,
⟨f|S₃|i⟩ = iπ(γ_f − γ_i)⟨f|W₁|i⟩: a difference of anomalous dimensions times a three-gluon vertex.

In φ⁴ theory the same happens for 2→4: the zero-mode element ⟨4|S|2⟩ is −iπ⟨4|[W₁,Γ₁]|2⟩ at second order **[C]**.

**Caveat.** This is a property of the free-mode basis. In the basis dressed by W, S = e^{−iπΓ} conserves D₀ to all orders. The physical
statement is that cylinder energy defined with free modes at I± is conserved up to four gluons and fails at five.

## 5. What is not claimed

- No loop statement for pure Yang-Mills or QCD.
- No derivation that free modes are the right asymptotic states in de Sitter.
- No new anomalous dimension: section 3 imports known ones.
- Outside perturbation theory only "evolution across de Sitter is e^{−iπD}" is claimed, not a common Hilbert space with free states.
