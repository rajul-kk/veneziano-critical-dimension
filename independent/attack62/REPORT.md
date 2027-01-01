# Referee report on `desitter/DESITTER.md`

**Verdict: major revision.** The core algebra (Lemma 1, Theorem 2 at tree level, Theorem 7) survived every test. Corollary 4 is false as
stated and contradicts the document's own Formula 5. The opposite-helicity closed form was published in 2004 and is not cited. The closest prior
work (tree amplitude = one-loop dilatation operator) is missing. The all-orders reading of S is only formal.

Scripts here, run with `python -X utf8 <name>`: `ym_pairs.py` (15 s; with argument 7, 74 s), `hamiltonian_check.py 5` (8 s) and `6` (22 s), `boost_test.py` (8 s),
`singlet5.py 7` (7 s), `signs_and_konishi.py` (1 s), `vacuum_divergence.py` (1 s). `dscheck.py` was rerun: all its checks pass.

## Findings

| # | Where | Severity | Finding |
|---|---|---|---|
| 1 | Cor. 4, title | fatal as stated, repairable | The tree four-gluon amplitude does not commute with the free conformal group |
| 2 | Formula 5 | must fix | The opposite-helicity closed form is eq. (ggenergies) of hep-th/0412029, not cited |
| 3 | "What is old" | must fix | Zwiebel 1111.0083 and several others are not cited; Caron-Huot-Wilhelm is undersold |
| 4 | Theorem 2, scope (A) | must fix | Beyond tree level the free-mode matrix elements of S diverge; only the spectrum has a meaning |
| 5 | Cor. 6 | must fix | "Answers the question" is not fair; label and scope are wrong |
| 6 | Cor. 3 | must fix | The proof is already in 2612.27378 for gluons |
| 7 | Formula 5, swap entry | must fix | Sign and meaning of "∓ (helicities swap)" undefined; it is (−1)^{n+1} |
| 8 | Orderings | must fix | n is the wrong label for D(4;0,r): the r = 1 family is odd |
| 9 | Theorem 7 | minor | Shown on coloured/diagonal data only; the singlet amplitude is not given (it is non-zero, computed here) |
| 10 | Section 1 | minor | Which Taylor-Zhu definition is used |
| 11 | Lemma 1, scope (A) | minor | The internal Z4 can be anomalous in other conformal gauge theories |

### 1. Corollary 4 contradicts Formula 5 (fatal as stated)

*Statement.* "the tree four-particle amplitude is −iπ times the one-loop dilatation operator. It ... commutes with the free conformal
group ... So it is one number per conformal family."

*Why wrong.* Formula 5 contains c(k₁)+c(k₂), which depends on the level k and so differs inside one family. On colour-singlet pairs
T₁·T₂ = −N, so the terms do not drop out. `boost_test.py` takes the tree operator of `ym_pairs.py` (tested in finding 2) and the free P_μ:

| pair | max of [E, P_μ], c(k) removed | max of [E+c+c, P_μ], the tree amplitude |
|---|---|---|
| ++ | 4e-15 | 0.77 |
| +− | 3e-15 | 0.83 |

Example: on tr F₊F₊ the bracket is −2, on its descendants ∂_μ tr F₊F₊ it is −29/12.

*Source of the error.* In Coulomb gauge [D,J] = ±J holds only modulo the global charge Q^a. Taylor and Zhu derive exactly this: their boost
Ward identity has the source (g²/V)Q^aX^a (2612.27378, "Boost Ward identity"), and in their worked example A(1324) is sourced. Classically the c-terms are
−(1/4π²) Σ_k c(k) G_k^a Q^a, with G_k^a the colour charge at level k, and vanish on Q = 0. After normal ordering they leave the
one-body term +(N/4π²) Σ c(k_i), which only the one-loop self-energy can cancel. So for pure Yang-Mills at tree level
(scope B) the statement fails, and for N=4 (scope A) it is true of Γ₂ but Γ₂ is not the tree amplitude.

*Smallest repair.* "[Γ₂^tree, J₀] = Q^aX^a. Γ₂ = two-body tree part + one-body one-loop part; only the sum commutes, on singlets. The tree
amplitude fixes Γ₂ up to one-body terms." Change the title claim and "one-loop dilatation operator" in the same way. Also, for opposite
helicities there are two numbers per family (stay and swap), not one.

### 2. The opposite-helicity formula is not new (must fix)

Beisert, Ferretti, Heise, Zarembo, "One-Loop QCD Spin Chain and its Spectrum" (hep-th/0412029), list for the two-gluon modules

  E^{ff}_j = 2h(j+2) − 11/6,  E^{ff̄,1}_j = h(j−2) + h(j+2) − 11/6,  E^{ff̄,P}_j = 6(−1)^{j+1}/[(j−1)j(j+1)(j+2)].

This is the document's table entry by entry, apart from −11/6, which is the self-energy of pure Yang-Mills. The labels are j = r−2 for
D(4;0,r), j = n for the other equal-helicity families, and j = n+2 for opposite helicity. The document says only "the known pair of
twist-two gluon anomalous dimensions ... in another form" and gives no source for it (Section 5 does say no anomalous dimension is new). *Repair:* cite it for the whole table and claim only the
link to the de Sitter amplitudes. The paper gives two derivations, truncation of N=4 and the light-cone QCD results.

**The assumption itself is correct.** Two scripts test it, with no input from the document or from the harmonic action:

- `ym_pairs.py` computes whole blocks. It evaluates the complete channel function (contact + transverse exchange + Coulomb) with curl
  eigenmodes on an exact quadrature grid. That function has the same structure as the one in 2612.27378, so this script is independent of
  their closed kernel but not of their channel formula.
- `hamiltonian_check.py` removes that dependence. It starts from the energy functional H₃ + H₄ + Coulomb, sums all time orderings of
  second-order perturbation theory with SU(2) colour, and compares eight random matrix elements at total energy 5 and 6 (stay, swap
  and equal helicity) with `ym_pairs.py`. The largest difference is 2.2e-15. It shares the mode functions and the grid.

Results of `ym_pairs.py`:

- same c(k) for opposite helicities, same factor −(1/4π²)T₁·T₂, at total energy 4 to 7, i.e. n ≤ 3 for opposite helicity;
- eigenvalues H_n + H_{n+4} (stay) and H_n + H_{n+4} − (−1)^n 6/[(n+1)…(n+4)] (stay + swap), error below 2e-14, right multiplicities;
- ++ → ++ gives 2H_r with the right multiplicities; ++ → +− and ++ → −− vanish to 1e-15.

So "assumed the same here" can become "checked", with these ranges.

### 3. Missing and undersold prior work (must fix)

| Source | What it has | Distance |
|---|---|---|
| Zwiebel, [1111.0083](https://arxiv.org/abs/1111.0083) | the tree 4-particle amplitude, as an operator, is the one-loop dilatation operator of N=4; the 5-particle amplitude is D_{3→2} | very close: Cor. 4, and Γ₃ of Theorem 7, in flat space. **Not cited** |
| Caron-Huot, Wilhelm, [1607.06448](https://arxiv.org/abs/1607.06448) | "the dilatation operator is minus the phase of the S-matrix, divided by π", for any weakly coupled theory | very close: the sentence of Theorem 2 in flat space. Cited only as a formula for form factors |
| Beisert et al., [hep-th/0412029](https://arxiv.org/abs/hep-th/0412029) | all gluon two-body energies | contains the table of Formula 5. **Not cited** |
| Kim, Klose, Plefka, [hep-th/0306054](https://arxiv.org/abs/hep-th/0306054) | N=4 reduced on S³ to its lowest modes: "the one-loop anomalous dimensions of pure scalar operators are completely captured" by the resulting Hamiltonian | cylinder energy shift = Γ₂, for scalar lowest modes only. **Not cited** |
| Farren, McCulloch, Pajer, Tong, [2603.08794](https://arxiv.org/abs/2603.08794) | the imaginary part of the late-time wavefunction is fixed to all loops by its renormalisation-scale dependence; compares itself with Caron-Huot-Wilhelm | nearest de Sitter statement of the type "phase = scaling", but for the Poincaré-patch wavefunction of shift-symmetric scalars, with no S-matrix and no dilatation operator. **Not cited** |
| Leblond, Marolf, Myers, [hep-th/0211025](https://arxiv.org/abs/hep-th/0211025) | the free conformally coupled scalar goes from I⁻ to I⁺ of dS4 by the antipodal map and signs | free scalar case of Lemma 1. **Not cited** |
| Kravchuk, Simmons-Duffin, [1805.00098](https://arxiv.org/abs/1805.00098) | 𝒯 and its phase | cited correctly |
| Lindsay, Taylor, [2610.20707](https://arxiv.org/abs/2610.20707), [2512.13781](https://arxiv.org/abs/2512.13781); Taylor, Zhu, [2509.25407](https://arxiv.org/abs/2509.25407) | Poincaré-patch S-matrix, Ward identities, scalars | same programme; no dilatation or anomalous-dimension statement found in the text. Not cited |

*Citing papers* (INSPIRE, 28 Dec 2026):

| Paper | Citations | Relevant ones |
|---|---|---|
| 2411.02504 | 10 | 2509.25407, 2512.13781, 2604.24844, 2610.20707, 2612.27378 (same programme) |
| 2604.24844 | 7 | 2612.27378, 2610.20707; 2610.28724 is on gluon wavefunction coefficients in momentum space |
| 2612.27378 | 0 | |
| 1607.06448 | 94 | 2603.08794 (above) |

For the other papers that cite the first two I searched the source text for dilatation operator, anomalous dimension, integrability,
Einstein cylinder and antipodal map. None states a link between a de Sitter S-matrix and the dilatation operator. The nearest in method is
2611.15868, which obtains wavefunction coefficients of a conformally coupled scalar with a cubic interaction from the Einstein static
universe. For 1607.06448 I searched titles and abstracts (93 of 94 have one), not full texts.

I found no earlier statement that the *global de Sitter* S-matrix is conjugate to exp(−iπΓ). That narrow claim stands as far as this
search goes (the lists above, three arXiv queries and about ten web queries).

### 4. Beyond tree level S in the free basis is formal (must fix)

*Statement.* Scope (A): the theorem holds "order by order in g" for N=4, S = W e^{−iπΓ}W⁻¹.

*Problem.* The slab has sharp ends, so W has ultraviolet divergences that no coupling renormalisation removes. Since Γ|0⟩ = 0, the first
correction to the vacuum element is −iπ⟨0|W₁ΓW₁†|0⟩, a sum over states created from the vacuum. In φ⁴ all terms have one sign and
`vacuum_divergence.py` gives partial sums growing as the cutoff to the power 2.91, 2.93, … 2.97, i.e. Λ³. A change of λ acts through Γ₁,
which kills the vacuum, so it cannot help. In N=4 the same term appears at order g⁴ with Γ₂ ≥ 0 on singlets, so nothing cancels between
states; I did not compute its growth. These are the usual divergences on initial and final time slices.

*Repair.* State that for loops only the conjugacy class (the eigenphases) is claimed, and that matrix elements between free states need
boundary renormalisation. Section 5 says only that free modes are not derived as asymptotic states, which is a different point.

### 5. Corollary 6 (must fix)

- Taylor and Zhu close with a statement, not a question: the simplicity "indicates a connection between de Sitter Yang-Mills theory and
  integrable systems". It is about *tree-level Yang-Mills with two gluons and open colour indices*.
- The simplicity of a 2→2 kernel comes from conformal symmetry (a function of the family only, plus c(k)) in any classically conformal
  theory, integrable or not. Integrability says something only about long single-trace states.
- "To all orders" for two-gluon states needs wrapping corrections, i.e. the quantum spectral curve, not the asymptotic chain. The all-loop
  planar spectrum is a well-tested conjecture, so "[P, given ...]" should be "[conditional]". Non-planar mixing is outside the claim.

*Repair.* Use the direct link: hep-th/0412029 shows that the one-loop planar operator on self-dual gluon fields with derivatives, whose two-body part is
exactly the ++ kernel here, is an integrable chain in *pure* Yang-Mills. That is closer to their remark than planar N=4. Say "supports
their suggestion", not "answers their question".

### 6. Corollary 3 (must fix the attribution)

The proof is right for every field content: every massless field has j+j' = ω−1, so the triangle rule gives ω₁ ≤ ω₂+ω₃−1; 0→3 has
ΔE > 0. But 2612.27378, Sec. 2, has the same three steps for gluons: the bound |k_i−k_j|+1 ≤ k ≤ k_i+k_j−1 "excludes zero total signed
frequency", the sum is even, the time integral vanishes. "Found by computation and ask for a reason" describes only 2604.24844. That paper
also finds zero for the non-conformal F³ vertex, which this argument does not cover. *Repair:* credit them and claim the extension to
scalars and fermions.

### 7. The swap entry (must fix)

"∓6/[…] (helicities swap)" gives neither the operator nor the sign rule. The operator, computed for n ≤ 3 and with general n from hep-th/0412029, is

  Γ₂ = −(1/4π²) T₁·T₂ [ H_n + H_{n+4} + c(k₁) + c(k₂) + P_c E_P ],  E_P = (−1)^{n+1} 6/[(n+1)(n+2)(n+3)(n+4)],

with P_c the exchange of the two colours between the + and the − gluon. For singlets P_c = 1: n = 0 gives 11/6, n = 1 gives 10/3, n = 2 gives 59/15.

### 8. Ordering relations (must fix)

"Exchanging two identical-helicity gluons multiplies a family by (−1)^n" fails for the three families D(4;0,r), which carry no n (or n = 0). The
computed exchange signs are +, −, + for r = 0, 1, 2 and − for n = 1. *Repair:* use one label m with E = 2H_m, m = r or m = n+2; the
orderings are E, (−1)^m E, −(1+(−1)^m)E, and A(1324) vanishes for odd m. (`dscheck.py` already uses (−1)^r in `k2_pairs`.)

### 9. Theorem 7: true, but strengthen it (minor)

Attempts to break it failed:

- *Truncation.* Consistent. For k = 2 gluons of one helicity only k = 2 can be exchanged (triangle rule and parity), and the Coulomb source is constant
  on S³, so it is pure Q^a.
- *Gauge invariance.* `singlet5.py` uses all nine modes X_ia, SU(2), and normalised singlets |2⟩ ∝ tr a†a†, |3⟩ ∝ det a†. Exact evolution
  gives ⟨3|S|2⟩ = 6.1222i g'³; −iπ⟨3|[W₁,Γ₂]|2⟩ gives 6.1216i. The tree part alone is 8.1621i. Non-zero on singlets.
- *Γ₃.* Zero here, correctly; for other levels (e.g. 2+4 → 2+2+2) it is present and conserves D₀.
- *Classical test.* Real: it integrates the equations of motion without using W or Γ. But it shares the Hamiltonian and tests only
  the ΔE ≠ 0 part, on one data point.

*Better statement.* Between eigenstates of Γ₂ with ΔE ≠ 0, ⟨f|S₃|i⟩ = iπ(γ_f − γ_i)⟨f|W₁|i⟩. With N=4 one-body terms, γ(tr F₊²) = 0 and
γ(tr F₊³) = 3Ng²/4π² at N = 2, the Konishi value, so the singlet element is 12.243i g'³. The five-gluon violation of cylinder energy is then
a difference of anomalous dimensions times a three-gluon vertex. The caveat in the document is adequate.

### 10. Which S (minor)

The slab operator is the one used in 2612.27378 ("equivalent to those on the unit Einstein cylinder"). `hamiltonian_check.py` shows that
Hamiltonian perturbation theory gives the contact + transverse + Coulomb channel sum, so derivative couplings and the instantaneous term
cause no mismatch at order g² in the eight elements tested. The *derivation* in 2411.02504
uses a static-patch boost; its slices have X₀/X₁ = tanh τ and cover only |X₀| < |X₁|. Say that the covariant slab formula is adopted.

### 11. Anomaly (minor)

ψ → iψ on all left-handed Weyl fermions is anomaly-free in N=4, but in SU(N) with N_f Dirac flavours the one-instanton factor is (−1)^{N_f}.
"A conformal gauge theory such as N=4" should say "in perturbation theory, or when this Z4 is not anomalous".

## Tried and could not break

- Lemma 1: phases −e^{−iπh} for h = 0, ±1/2, ±1, for creation and annihilation parts; Yukawa, gauge, quartic and gradient terms; cubic
  scalar excluded. V commutes with A by rotation symmetry, so e^{iπD₀} commutes with V, U and Γ.
- Theorem 2: algebra and ordering, W₁ sign, degenerate levels (only [Γ, D₀] = 0 is used), vacuum energy (an overall phase). Holds on coloured states too.
- Formula 5: normalisation, sign, c(k), eigenvalue assignment, both helicity cases.
- N=4 self-energy prediction: the algebra and sign are right; it is a consistency requirement, not a check, and was not computed.
- Theorem 7 in all parts, and the φ⁴ 2→4 statement.

## Significance

**3 out of 10 now** (incremental). The identification is short once "slab of length π" and textbook 𝒯 are put together, the flat-space version is known, and the
table is known. The value is explanatory: it accounts for Taylor-Zhu's selection rule and kernels, and Theorem 7 is a real new fact.

What would raise it to 4-5: a closed five-gluon amplitude for general k from [W₁,Γ₂] + Γ₃, with the formula of point 9; a definition of S with
boundary counterterms; one genuine loop-level de Sitter amplitude; or a derivation of 2612.27378's kernels in a few lines from conformal symmetry.
