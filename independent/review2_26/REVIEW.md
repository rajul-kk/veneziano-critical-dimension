# Independent Referee Report: Theorems 2 & 26, Remark 5, Corollary 27

**Reviewed material:** `multiparticle/MULTIPARTICLE.md` (Section 1 hypotheses H1–H4; Section 2 Theorem 2; Section 3 Remark 5; Section "Pairing and unitarity single out the bosonic string", Theorem 26, Corollary 27, and necessity table), `multiparticle/sixpoint.py`, `multiparticle/uniqueness.py`, and Eq. (S34) of `arXiv:2610.01101`.

**Independent code written (all in `independent/review2_26/`):**
- `indep_sixpoint.py` — from-scratch derivation of the 6-point Koba-Nielsen level-2 scalar Gram matrix from the ABHY $u$-variable integral, symbolic + numerical eigenvalue checks + explicit 4D kinematics averaged over the exact $O(3)$ 2-design $B_3$.
- `indep_remark5.py` — from-scratch derivation of the level-2 spin-1 mirror and twisted residues.
- `indep_uniqueness.py` & `indep_n5_exact.py` — exact deterministic $\mathbb{Q}$ solves at $n = 5$ (with and without dihedral symmetry) and independent mod-$p$ solves at $n = 6$ (`top = 4` and `top = 5`, primes $1000033$ and $1000037$).

---

## Verdicts

| Result | Verdict |
|---|---|
| **Theorem 2** (six-point ghost of Koba-Nielsen for every $m^2 > -1, D \ge 3$) | **Correct with repairs** (result and core algebra are right; minor rigour/exposition gaps on $D=3$ parity, unphysical kinematics, and why level-1 structure is not assumed) |
| **Remark 5** (twisted half-ladder of `arXiv:2609.28617`) | **Correct with repairs** (conclusion and all spin-1 overlap/determinant formulas are right; bullet 1's counterexample Lagrangian is wrong for spin 1) |
| **Theorem 26** (pairing + unitarity single out scalar tower or bosonic string) | **Correct with repairs** (main theorem, Step 3 algebra, $m^2$ case split, and Eq. S34 reduction are right; gaps in Step 1 for massless rank $\ge 3$, Step 4 / final sentence for level $(2,2,2)$ outside P3, and H3 on independent $X_{ij}$ in $D=3,4$) |
| **Corollary 27** (isometry to bosonic string; $m^2=0$ ghost) | **Correct with repairs** (27(b) is right; 27(a) omits "and all levels" and sketches the irrep/3-point isometry proof too briefly) |
| **"Is each hypothesis needed?" table** | **Needs repairs** (overclaim on Row 4 for $m^2 < -1$; minor inaccuracy on Row 2) |

---

## Numbered List of Problems

### 1. Wrong counterexample Lagrangian for spin 1 in Remark 5
- **Severity:** Moderate
- **Location:** `multiparticle/MULTIPARTICLE.md`, Section 3 (Remark 5), bullet 1, lines 165–167.
- **Why:** Remark 5 analyzes the level-2 **spin-1** state `(2,1)` and writes: *"A hermitian term $i\lambda \operatorname{Tr}(\Phi[\varphi,\sigma])$ contributes $-\lambda^2$ to the first and $+\lambda^2$ to the second."* There are two errors here:
  1. $\Phi_\mu$ is a vector, so $\operatorname{Tr}(\Phi[\varphi,\sigma])$ is not Lorentz invariant (it omits a derivative $\partial_\mu$).
  2. Once the derivative is restored ($\varphi \overleftrightarrow{\partial}_\mu \sigma = \varphi\partial_\mu\sigma - (\partial_\mu\varphi)\sigma$), the **commutator** $i\lambda\operatorname{Tr}(\Phi^\mu[\varphi,\overleftrightarrow{\partial}_\mu\sigma])$ produces a *real* coupling $+\lambda\,\epsilon\cdot(p_\sigma - p_\varphi)$ (since $i(-i)=+1$) that is **twist-odd** — the *same* twist parity as $g_i$ for spin-1 $\Phi\varphi\varphi$ — and contributes $+\lambda^2$ to *both* the mirrored overlap and the twisted-normalized $m_4$. The Hermitian term that actually violates the twisted inequality (and generates the **twist-even** part of $u$ noted in bullet 2) is the **anticommutator** $\lambda\operatorname{Tr}(\Phi^\mu(\varphi\overleftrightarrow{\partial}_\mu\sigma + \sigma\overleftrightarrow{\partial}_\mu\varphi))$ with real $\lambda$, whose coupling $-i\lambda\,\epsilon\cdot(p_\sigma - p_\varphi)$ is purely imaginary and twist-even, contributing $+\lambda^2$ to the mirrored overlap and $-\lambda^2$ to the twisted one. (The commutator without derivatives only applies to a *scalar* $\Phi$.)
- **Suggested repair:** Replace $i\lambda\operatorname{Tr}(\Phi[\varphi,\sigma])$ with $\lambda\operatorname{Tr}(\Phi^\mu(\varphi\overleftrightarrow{\partial}_\mu\sigma + \sigma\overleftrightarrow{\partial}_\mu\varphi))$ (twist-even, purely imaginary coupling $-i\lambda$) for spin-1 $\Phi_\mu$.

### 2. Step 1 of Theorem 26 is too glib for massless states of rank $\ge 3$ (all-levels extension)
- **Severity:** Moderate
- **Location:** `multiparticle/MULTIPARTICLE.md`, Theorem 26, Step 1, line 610.
- **Why:** Step 1 asserts: *"For massless states the projector is replaced by contractions of conserved currents and their traces, and the count is the same."* This is exact for rank $\le 2$ (vector, graviton, 2-form), which covers the finite-level P3 statement ($n \le 2$). However, the "all $n$ and all levels" statement must establish the degree bound for all $n$ and all levels *before* invoking Eq. (S34), which includes $m^2 = -k$ ($k \ge 3$) where level $k$ is massless of rank up to $k$ (and still relevant in Case (a)). For Fronsdal spin $s \ge 3$ and general mixed-symmetry massless fields, gauge invariance only forces conservation up to trace terms (e.g. $P^\mu L_{\mu\nu\rho} = \eta_{\nu\rho} W_L + P_{(\nu} U_{\rho)}$), so simply replacing $g^\perp_{\mu\nu}$ by $\eta_{\mu\nu}$ is not valid.
- **Suggested repair:** Prove the general massless rank-$r \le n$ bound by writing the physical polarization sum in terms of $g^\perp_{\mu\nu} = \eta_{\mu\nu} - (P_\mu q_\nu + q_\mu P_\nu)/(P\cdot q)$ and choosing the reference null vector $q$ in the span of momenta on one side of the cut (taking a side with $\ge 3$ legs; at $n=4$ both sides are strictly conserved). Then $P\cdot q$ involves no crossing chords, each of the $r$ factors of $g^\perp$ contributes degree $\le 1$ in crossing chords, and $q$-independence (gauge invariance) implies the residue is a polynomial of degree $\le r \le n$ in the crossing chords.

### 3. Step 4 and final sentence of Theorem 26 overclaim under P3 alone (total level $\le 5$ omits $(2,2,2)$)
- **Severity:** Moderate
- **Location:** `multiparticle/MULTIPARTICLE.md`, Theorem 26, line 601 and Step 4, line 624.
- **Why:** P3 covers maximal residues of $A_6$ with every level $\le 2$ and **total level $\le 5$**. The residue at levels $(2, 2, 2)$ has total level $6 > 5$ and is not constrained by P3. Thus in Case (a) under P3 alone:
  1. Step 4's claim *"The states made by joining $\varphi$'s at a given level then have equal mutual products, so they are one and the same vector, a scalar of norm 1"* holds for $|\varphi\varphi\rangle$ and $|(1,0)\varphi\rangle$ at level 2 (since $(0,2,0), (1,2,0), (1,2,1)$ have total level $\le 4 \le 5$), but does **not** follow for $|(2,0)\varphi\rangle$: its inner products with $|\varphi\varphi\rangle$ and $|(1,0)\varphi\rangle$ are 1 (total levels $4, 5$), yet its own norm $\langle (2,0)\varphi | (2,0)\varphi \rangle$ sits at $(2,2,2)$ (total level 6) and is unconstrained. Hence $|(2,0)\varphi\rangle = |\varphi\varphi\rangle + |\perp\rangle$ is allowed, where $|\perp\rangle$ can even be a spin-1 or spin-2 state at level 2 orthogonal to $|\varphi\varphi\rangle$ and $|(1,0)\varphi\rangle$.
  2. Consequently, the sentence on line 601 (*"So with one exchanged state of spin $\ge 1$ at a level $\le 2$, only (b) is left"*) is false as stated under P3 alone unless restricted to states exchanged in the residues covered by P3 (or coupled to $\varphi\varphi$ or $(1,0)\varphi$).
- **Suggested repair:** Restrict Step 4's state-equality conclusion under P3 to states whose mutual inner products lie within total level $\le 5$ (noting that all states are unified once pairing holds at all levels), and qualify line 601 as *"with one state of spin $\ge 1$ exchanged in the residues covered by P3 (e.g. in $A_4$ at level 1 or 2)"*.

### 4. Overclaim in Row 4 of the "Is each hypothesis needed?" table ("Positivity" dropped)
- **Severity:** Moderate
- **Location:** `multiparticle/MULTIPARTICLE.md`, table after Corollary 27, Row 4, line 653.
- **Why:** The table claims that dropping *Positivity* yields *"Koba-Nielsen for every $m^2$"*. For $m^2 < -1$, Koba-Nielsen has $\rho_1(Y_{24}) = 1 - Y_{24}$, which is a **spin-1 tachyon** at level 1 ($m^2 + 1 < 0$). That violates P1's explicit clause *"A level with $m^2 + n < 0$ has only scalars"*, not only positivity (and at $m^2 = -1$, dropping positivity also allows $D > 26$).
- **Suggested repair:** Change to *"Koba-Nielsen for $m^2 > -1$ (any $D \ge 3$) and $m^2 = -1, D > 26$ (and for $m^2 < -1$ if spinning tachyons are also allowed)"*.

### 5. Theorem 2, Step 2: $O(D-1)$ average in $D = 3$ without assuming parity
- **Severity:** Minor
- **Location:** `multiparticle/MULTIPARTICLE.md`, Theorem 2, Step 2, line 109.
- **Why:** The parenthetical *"(the residue contains only dot products, so parity is included)"* justifies replacing $SO(D-1)$ by $O(D-1)$ only on the Koba-Nielsen side, not on the unitary Hilbert-space side. In $D = 3$, $\epsilon_{\mu\nu\rho} p_1^\mu p_2^\nu p_3^\rho = \sqrt{e}\,\epsilon_{ab} p_3^a k^b \neq 0$, so a parity-violating unitary theory could have parity-odd couplings for a level-2 scalar. The $O(D-1)$ average is still valid, but for a two-step reason: because the Koba-Nielsen residue is invariant under simultaneous reflection of left and right momenta, a single $O(D-1)$ average on the right equals the double $O(D-1)$ average over left and right; on the Hilbert-space side, the double average projects each scalar coupling onto its parity-even part (keeping the Gram matrix positive semidefinite) while annihilating every non-trivial $SO(D-1)$ irrep (since $SO(D-1) \subset O(D-1)$).
- **Suggested repair:** Add one sentence giving the double-average argument.

### 6. Theorem 2, Steps 2–3: Unphysical / imaginary kinematics and exact threshold omitted in proof
- **Severity:** Minor
- **Location:** `multiparticle/MULTIPARTICLE.md`, Theorem 2, Steps 2–3, lines 108–117.
- **Why:** For $m^2 > (2\sqrt{3}-3)/3 \approx 0.1547$ (level 1 on $X_{13}$) and $m^2 > 2/3$ (level 0 on $X_{13}$), the spatial momentum square $\vec{p}_3 \cdot \vec{p}_3$ is negative (imaginary $\vec{p}_3$), and for $m^2 > 0$ at $X_{13} = -m^2$, $\vec{k}^2 < 0$. The proof writes $|\vec{P}_1|^2$ without noting it is the *bilinear* square $\vec{P}_1 \cdot \vec{P}_1$ (negative above threshold, not a Hermitian norm), and does not explain why positivity of the Gram matrix survives analytic continuation to complex momenta. Also, at the exact threshold $1 - 6m^2 - 3m^4 = 0$, taking $\vec{p}_3 = \vec{0}$ would force $\kappa = 0$; one needs a nonzero complex null vector $\vec{p}_3 \in \mathbb{C}^{D-1}$ (which exists because $D - 1 \ge 2$) so that $\kappa$ stays an independent variable.
- **Suggested repair:** Note briefly in Steps 2–3 (not only in Section 6) that $\vec{P}_1^2$ is the bilinear square, that the $O(D-1)$ average is an algebraic polynomial projection killing all spin $\ge 1$ tensors even on complex vectors, and that for level-2 scalars $R_L^{(1)}(\Phi_i)$ depends only on the Lorentz invariant $\kappa$ (polynomial $u_i + w_i \kappa$ whose coefficients $u_i, w_i$ are constant couplings conjugated on the mirror side, evaluated at real $\kappa, \kappa'$).

### 7. Theorem 2, Hypotheses (K) vs Step 3: Role of level-1 states and locality
- **Severity:** Minor
- **Location:** `multiparticle/MULTIPARTICLE.md`, Theorem 2, lines 99–113.
- **Why:** Hypotheses (K) state that *nothing* is assumed on degeneracy or other residues, yet Step 3 labels $u = |(1,0)\varphi\rangle$ and $w = |(1,1)\varphi\rangle$ as level-1 spin-0 and spin-1 states. In fact, no assumption on level-1 states is needed: if $\operatorname{Res}_{X_{13}=-c} A_4(1,2,3,\Phi_i) = f_i(\kappa)$ is regular in $\kappa$ (which implicitly uses locality: no simultaneous pole in the crossing channel $X_{24}$), then positivity of $\sum_i f_i(\kappa) f_i(\kappa')^*$ matching the bilinear Koba-Nielsen kernel forces $\sum_i |f_i''(\kappa)|^2 = 0$, hence $f_i(\kappa) = u_i + w_i \kappa$ automatically.
- **Suggested repair:** State locality (no simultaneous crossing pole) in (K) and define $u, w$ directly as the $\kappa^0, \kappa^1$ coefficients without invoking level-1 spin states.

### 8. Theorem 26, P1/P3 & Step 1: Factorisation on independent $X_{ij}$ in $D = 3, 4$
- **Severity:** Minor
- **Location:** `multiparticle/MULTIPARTICLE.md`, Theorem 26, P1–P3 and Step 1, lines 587–593, 606–613.
- **Why:** P3 specifies that pairing is imposed on the functions of independent $X_{ij}$ of H2 even in $D = 3, 4$. Step 1 implicitly assumes H3 (factorisation into $L \cdot \Pi \cdot R$ built from metric and momenta, with polynomial 3-point vertices) also holds as an algebraic identity in the independent $X_{ij}$ (not merely on the $D$-dimensional Gram variety, where adding a Gram determinant would violate the degree bound in independent $X_{ij}$).
- **Suggested repair:** State in P1/P3 that H3 holds on the independent $X_{ij}$ of H2.

### 9. Corollary 27(a): Missing "and all levels" and compressed isometry proof
- **Severity:** Minor
- **Location:** `multiparticle/MULTIPARTICLE.md`, Corollary 27(a), lines 637–640.
- **Why:** Corollary 27(a) writes *"if pairing holds for all $n$ and a state of spin $\ge 1$ is exchanged at a level $\le 2$"*, omitting **"and all levels"** (which is present in Theorem 26, line 600, and needed to fix residues above level 2) and inheriting Problem 3's phrasing on "exchanged at a level $\le 2$". Also, the one-sentence *Reason* omits how different $SO(D-1)$ / $SO(D-2)$ irreps are separated (group-character projection on mirrored maximal residues) and how cubic couplings among three excited states are fixed (maximal residues on snowflake/star triangulations joining three trees at a central triangle).
- **Suggested repair:** Add *"and all levels"*, qualify the spin $\ge 1$ state as in Problem 3, and add one sentence on irrep projection and three-tree (star) maximal residues.

### 10. Row 2 of "Is each hypothesis needed?" table ("Six points" dropped)
- **Severity:** Minor
- **Location:** `multiparticle/MULTIPARTICLE.md`, table after Corollary 27, Row 2, line 651.
- **Why:** Saying *"$R_5 = t R_5^{\text{KN}} + 1 - t$ is allowed by steps 1 to 3 for every $t$"* is slightly inaccurate because step 3 is the six-point factorisation step (only steps 1–2 and five-point level-0 factorisation apply). Moreover, the statement *"Whether positivity at five points leaves $0 < t < 1$ was not studied"* is easily resolved: for every $0 < t < 1$ (e.g. at $m^2 = -1, D \le 26$ or $-1 < m^2 \le 1/3, D < D_c(m^2)$), taking the direct sum of the string/KN spectrum (scaling $\varphi\varphi X$ by $\sqrt{t}$) and the scalar tower (scaling $\varphi\varphi\sigma$ by $\sqrt{1-t}$) with zero cross-couplings produces a completely unitary five-point system with $R_5 = t R_5^{\text{KN}} + (1 - t)$.
- **Suggested repair:** Change *"steps 1 to 3"* to *"steps 1–2 and five-point factorisation"* and optionally note the direct-sum construction showing $0 < t < 1$ survives positivity at five points.

### 11. `Checks (uniqueness.py)`: Unstated lifting/Hadamard justification and non-fan check
- **Severity:** Minor
- **Location:** `multiparticle/MULTIPARTICLE.md`, lines 664–668, and `multiparticle/uniqueness.py`, lines 156–181.
- **Why:** The mod-$p$ upper bound $\dim_{\mathbb{Q}}(\ker M_{\text{all}}) \le \dim_{\mathbb{F}_p}(\ker M_{\text{sample}})$ is valid only if every mod-$p$ point `point` in `equation()` lifts to a genuine rational point on the pairing locus over $\mathbb{Q}$ (with denominator coprime to $p$). This *is* true here because `fixed[:-1]` has $\le 9$ rows in $\{0, \pm 1\}$ of $\ell_2$-norm $\le 2$, so by Hadamard's inequality every nonzero minor has magnitude $\le 2^9 = 512 \ll p = 1000003$; however, this lifting step is not mentioned. Also, `check()` verifies `span(KN, 1)` only on the fan triangulation, relying implicitly on Appendix VI of `arXiv:2610.01101` for $R^{\text{KN}} \in \ker M$ across all 14 triangulations.
- **Suggested repair:** Mention both the unimodularity/Hadamard lifting condition ($p > 512$) and that $R^{\text{KN}} \in \ker M$ over $\mathbb{Q}$ is supplied by `arXiv:2610.01101` Appendix VI so that the squeeze $2 \le \dim_{\mathbb{Q}}(\ker M) \le 2$ closes rigorously.

---

## What I Verified Independently and How

1. **Independent six-point level-2 Gram matrix (`indep_sixpoint.py`):**
   - Started from the 9 ABHY cross-ratios $u_{ij}$ of the hexagon, verified all 9 $u$-equations, the Parke-Taylor Jacobian in $(z_2, z_3, z_4)$, and every exponent of the Koba-Nielsen integrand.
   - Independently derived the exact $3 \times 3$ scalar Gram matrix $G(m^2, D)$ in the rest frame of $p = p_1 + p_2 + p_3$ with mostly-plus metric, explicit mirroring $(p_4, p_5, p_6) = (-p_3', -p_2', -p_1')$, and exact $O(D-1)$ averages.
   - Confirmed symbolically: $G$ is symmetric, $G_{00} = \frac{(D+8)m^4 + (2D-14)m^2 + 4}{8(D-1)}$, $\det G = -\frac{(m^2+1)^4}{4(D-1)(m^2+2)}$, and the $D$-dependent part has rank 1.
   - Confirmed control case $m^2 = -1$: $G(-1, D) = \operatorname{diag}\!\left(\frac{26-D}{8(D-1)}, 0, 0\right)$ (rank 1, positive semidefinite for all $D \le 26$, zero at $D = 26$, negative eigenvalue $-1/208$ at $D = 27$).
   - Checked eigenvalues numerically at 16 $(m^2, D)$ pairs covering $m^2 \in \{-1, -1/2, 0, 1/4, 1, 5\}$ and $D \in \{3, 4, 10, 25, 26, 27\}$: every $m^2 > -1$ has a strictly negative eigenvalue.
   - Cross-checked against explicit 4D kinematics (strictly real momenta at $m^2 = 0, -1/2$; complex below-threshold momenta at $m^2 = 1$; control $m^2 = -1$) averaged over the 48-element hyperoctahedral group $B_3 \subset O(3)$ (verified exact 2-design for $O(3)$): all eigenvalues and determinants match the symbolic formula to $< 10^{-11}$.
   - Verified every step of Theorem 2's proof (Steps 1–5) by hand and ran `sixpoint.py` (`gram`, `twist`, `direct`): all passed.

2. **Independent Remark 5 check (`indep_remark5.py`):**
   - Derived the level-2 spin-1 (coefficient of $\vec{p}_3 \cdot \vec{p}_3'$) residues at $(0,2,0), (0,2,1), (1,2,0), (1,2,1)$ in mirror ordering and $(1,2,1)$ in twisted ordering ($X_{46} = -c$ via $z_4 = 1 - w_4$).
   - Confirmed $v\cdot v = c$, $v\cdot u = ce/2$, $u\cdot u = c(e^3+1)/(4e)$, twisted overlap $-u_{\text{tw}} = c(e^3-1)/(4e)$, mirror determinant $+c^2/(4e)$, twisted determinant $-c^2/(4e)$.
   - Independently checked Hermitian conjugation of spin-1 derivative couplings $\operatorname{Tr}(\Phi^\mu [\varphi, \overleftrightarrow{\partial}_\mu \sigma])$ vs $\operatorname{Tr}(\Phi^\mu \{\varphi, \overleftrightarrow{\partial}_\mu \sigma\})$, catching Problem 1.

3. **Theorem 26 & `arXiv:2610.01101` check:**
   - Read Sections III–V and Eq. (S34) of `arXiv:2610.01101` directly on arXiv: confirmed Eq. (S34) uses only 1D pairing + joint crossing-spin bound (no Regge bound, no factorisation, no cyclic symmetry) to prove $R^T_{n,\mathbf{m}} = t_n R^{T,\text{str}}_{n,\mathbf{m}} + q_n$ for all $n \ge 5$.
   - Audited P1–P3, Steps 1–6, hidden assumptions ($\varphi$ self-conjugate, $A(\varphi\varphi\varphi)\neq 0$, unique level-0 state $\varphi$, no $\epsilon$ tensor, levels in P3), Corollary 27, and every row of the necessity table.
   - Tested a spin-3 massless projector numerically in $D = 5$ and verified the $q$-on-one-side degree bound argument for general massless representations.

4. **Independent uniqueness solves (`indep_n5_exact.py`, `indep_uniqueness.py`):**
   - **$n = 5$ (levels $\le 2$, total $\le 4$), exact deterministic $\mathbb{Q}$ arithmetic (no randomness, no mod $p$):**
     - With dihedral symmetry: 33 unknowns, rank 31, nullity **2**; verified equal to $\operatorname{span}(R_5^{\text{KN}}, 1)$ across all 5 triangulations and all levels.
     - Without dihedral symmetry: 230 unknowns, rank 228, nullity **2**.
   - **$n = 6$ (levels $\le 2$), independent mod-$p$ implementation:**
     - `top = 4`, $p = 1000033$: 315 unknowns, rank 312, nullity **3** (confirming `top = 5` is required).
     - `top = 5`, $p = 1000033$: 509 unknowns, rank 507, nullity **2**, matching $\operatorname{span}(R_6^{\text{KN}}, 1)$ on all fan levels $\le 5$.
     - `top = 5`, $p = 1000037$: 509 unknowns, rank 507, nullity **2**, matching $\operatorname{span}(R_6^{\text{KN}}, 1)$ on all fan levels $\le 5$.
   - Ran `multiparticle/uniqueness.py 1000003`: passed cleanly (33 and 509 unknowns, 2 solutions).

---

## What I Did Not Check

- The internal proof of Eq. (S34) inside `arXiv:2610.01101` (beyond verifying its stated hypotheses, statement, and independence of Regge bounds/factorisation) and its Appendix VI proof that $R^{\text{KN}}$ satisfies all pairing equations.
- `sixpoint.py moments` (the omitted polynomial $C$ and comparison with `arXiv:2609.28617` eqs. 142, 162–163) and the Lean formalization in `../lean/`.
- Exact $\mathbb{Q}$ (non-modular) elimination at $n = 6$ (verified via two independent fresh primes plus Hadamard lifting instead) or non-fan evaluations of $R_6^{\text{KN}}$ directly from $u$-variables at $n = 6$.
- Sections of `MULTIPARTICLE.md` outside the requested scope (Theorems 1, 6–25, except where referenced by Theorem 26 or the necessity table).

---

## Summary

The core conclusions of **Theorem 2**, **Remark 5**, **Theorem 26**, and **Corollary 27** all hold, and all four earn the verdict **correct with repairs**.

My independent from-scratch derivation of the six-point Koba-Nielsen level-2 scalar Gram matrix (`indep_sixpoint.py`, verified symbolically and via an exact 48-element $O(3)$ 2-design on explicit 4D real and complex kinematics) confirms $\det G = -(1+m^2)^4/[4(D-1)(2+m^2)] < 0$ for every $m^2 > -1, D \ge 3$, while the control $m^2 = -1$ gives $G = \operatorname{diag}((26-D)/[8(D-1)], 0, 0)$ with no ghosts for $D \le 26$. Theorem 2's proof needs minor repairs to justify the $O(D-1)$ average in $D = 3$ without assuming parity (double average), to address bilinear squares and complex momenta above threshold ($m^2 > 0.1547$), and to avoid referring to $u, w$ as level-1 spin states when no level-1 hypothesis is stated.

In **Remark 5**, my independent calculation (`indep_remark5.py`) reproduces every spin-1 mirror and twisted overlap and determinant ($\pm c^2/(4e)$). However, bullet 1's counterexample Lagrangian $i\lambda\operatorname{Tr}(\Phi[\varphi,\sigma])$ is wrong for a spin-1 vector $\Phi_\mu$: it lacks a derivative, and the derivative commutator is twist-odd (real coupling) rather than twist-even; the actual counterexample is the anticommutator $\lambda\operatorname{Tr}(\Phi^\mu\{\varphi,\overleftrightarrow{\partial}_\mu\sigma\})$.

In **Theorem 26**, Step 3's algebra, the $m^2 < -1, = -1, > -1$ split, and Step 6's appeal to Eq. (S34) of `arXiv:2610.01101` are sound, and `uniqueness.py`'s mod-$p$ upper-bound logic is rigorous (Hadamard bound $\le 512 \ll p$). Independent exact $\mathbb{Q}$ solves at $n = 5$ (both with and without dihedral symmetry) and independent mod-$p$ solves at $n = 6$ (two fresh primes; confirming nullity 3 at `top = 4` and nullity 2 at `top = 5`) all agree. Four repairs are needed: (1) Step 1's massless degree bound for rank $\ge 3$ (all-levels case) should use a one-sided reference null vector $q$ rather than assuming strict conservation; (2) Step 4 and line 601 overclaim under P3 alone because $(2,2,2)$ has total level $6 > 5$, leaving $|(2,0)\varphi\rangle$ unconstrained in norm; (3) Corollary 27(a) omits *"and all levels"*; and (4) Row 4 of the necessity table overclaims *"Koba-Nielsen for every $m^2$"* when dropping positivity, since $m^2 < -1$ also violates P1's no-spinning-tachyon condition.
