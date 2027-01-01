# Independent Referee Report: Theorems 28–30, Corollary 29, Worldsheet Discussion, and `Spectrum.lean`

Target material reviewed:
- [MULTIPARTICLE.md:557-750](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:557)
- [spectrum.py](D:/Work/science/veneziano-critical-dimension/multiparticle/spectrum.py)
- [superstring.py](D:/Work/science/veneziano-critical-dimension/multiparticle/superstring.py)
- [Spectrum.lean](D:/Work/science/veneziano-critical-dimension/lean/Spectrum.lean)

All independent verification scripts live in `D:/Work/science/veneziano-critical-dimension/independent/review28_30/`:
- [check_thm28.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_thm28.py)
- [check_extra.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_extra.py)
- [check_bcr.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_bcr.py)
- [check_ns.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns.py)
- [check_ns_compare.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns_compare.py)
- [check_ns_detail.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns_detail.py)
- [check_ns_mhalf.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns_mhalf.py)

---

## Verdicts per Result

| Result | Location | Verdict |
|---|---|---|
| **Theorem 28** (level spectrum from pairing) | [MULTIPARTICLE.md:674-693](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:674) | **Correct with repairs** — parts (a) and (b) for $t \neq 0$ are valid and clean; the standalone $t = 0$ clause is false under the sign rule without the gap condition, and Hypotheses (S) cite H1 (which forbids massless levels) despite Corollary 29. |
| **Corollary 29** (spacing, $m^2 = -\kappa$, $D \le 26$) | [MULTIPARTICLE.md:695-697](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:695) | **Correct with repairs** — no logical circularity with Theorem 26, but normalisation/monotonicity of $\mu_n$, the H1-vs-P1 mismatch at massless level 1, and the meaning of P3 before spacing is proved must be stated. |
| **Baker-Coon-Romans pairing claim** (arXiv:2311.04130) | [MULTIPARTICLE.md:699-700](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:699) | **Correct** — independently re-derived and verified at 7 values of $q$ (including $q < 0$). |
| **Worldsheet meaning of pairing** | [MULTIPARTICLE.md:711-720](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:711) | **Wrong / overclaimed in key details** — conflates OPE regularity ($K \ge 0$) with commutativity/locality ($K \in \mathbb{Z}$), states an OPE form false for $0$-picture NS vertex operators, and drops a sign in the contour-orientation argument. |
| **Theorem 30(a)** (6-point NS pairing on tested loci) | [MULTIPARTICLE.md:731](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:731) | **Correct with repairs** — verified independently on all 54 tested cases, but the Definition of $A_6$ ([MULTIPARTICLE.md:728](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:728)) is incomplete (missing adjacent and opposite $c_{ij}$ formulas and the $4 \times 4$ Pfaffian domain). |
| **Theorem 30(b)** ($m^2 = -1/2$ and $D \le 10$ for NS family) | [MULTIPARTICLE.md:732-740](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:732) | **Correct with repairs** — the norm formula and its $D$-independence are exact, and the conclusion $D \le 10$ actually *does* follow from the stated 6-point residue (via its spin-1 sector!), **but the written proof imports $D \le 10$ from $A_4$ at $n = 2$ (and $m^2 \ge -1/2$ from $A_4$ at $n = 1$), neither of which is in the stated hypotheses.** |
| **`Spectrum.lean`** | [Spectrum.lean:1-143](D:/Work/science/veneziano-critical-dimension/lean/Spectrum.lean:1) | **Correct** — faithfully formalises steps 3–6 of Theorem 28 (for $t \neq 0$) with no hidden stronger hypotheses; $t = 0$ is not formalised (nor claimed to be). |

---

## Numbered List of Problems

### Problem 1 (Major) — Theorem 30(b): written proof imports $D \le 10$ (and $m^2 \ge -1/2$) from hypotheses not stated in the theorem
- **Location:** [MULTIPARTICLE.md:732-740](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:732)
- **Why:** Theorem 30(b) assumes only *"If the residues of $A_6$ at $Z_{13} = Z_{15} = -1$, $Z_{14} = -2$ come from positive norms, and no tachyon has spin, then $m^2 = -1/2$ and $D \le 10$."* However, the written proof:
  1. Uses the residue of $A_4$ at $n = 2$ ($Z_{13} = -2$, $M^2 = 1$) to deduce $D \le 10$. This is **not** part of the residue at $Z_{13} = Z_{15} = -1, Z_{14} = -2$.
  2. Uses the residue of $A_4$ at $n = 1$ ($Z_{13} = -1$, $M^2 = m^2 + 1/2$) to deduce $m^2 \ge -1/2$ (and note $\langle y, y \rangle > 0$ on $-3/2 < m^2 < -1/2$, so this step is genuinely necessary).
  3. Uses the crossed 6-point residue at $Z_{13} = Z_{46} = -1, Z_{14} = -2$ to compute $\langle A | B \rangle$.
- **Important mathematical finding:** Our independent full $O(D-1)$ irrep decomposition of $\operatorname{Res}_{Z_{13}=Z_{15}=-1, Z_{14}=-2} A_6$ at $m^2 = -1/2$ ([check_ns_mhalf.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns_mhalf.py)) shows that while its spin-0 projection vanishes identically at $m^2 = -1/2$, its **spin-1** coefficient is
  $$c_1 = \frac{10 - D}{9(D - 2)}$$
  (with hook$(2,1)$ coefficient $4/3$, spin-2 coefficient $4/9$, spin-3 and antisymmetric-2 zero). Thus $D \le 10$ *is* genuinely implied by positivity of the stated 6-point residue at $m^2 = -1/2$, even though the written proof does not extract it from there!
- **Suggested repair:** Either (a) expand the hypothesis of Theorem 30(b) to explicitly include positivity of the residues of $A_4$ at $n = 1, 2$ and of $A_6$ at $(Z_{13}, Z_{14}, Z_{15}) = (-1, -2, -1)$ and $(Z_{13}, Z_{14}, Z_{46}) = (-1, -2, -1)$, matching the existing proof; or (b) prove $D \le 10$ directly from the spin-1 projection of the $Z_{14} = -2$ residue above (still including $A_4$ at $n = 1$ or the level-1 pole factorisation to rule out $m^2 < -1/2$, and including the $(13, 14, 46)$ residue for $\langle A | B \rangle$).

### Problem 2 (Medium) — Theorem 28: the $t = 0$ clause is false under the sign rule without the gap condition
- **Location:** [MULTIPARTICLE.md:674-678](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:674), [MULTIPARTICLE.md:693](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:693)
- **Why:** The sentence *"For $t = 0$ every residue of $A_4$ is $1$, only scalars are exchanged between $\phi\phi$, and the masses stay free"* stands outside items (a) and (b), without specifying that under the **sign rule** the gap condition $\mu_{n+1} - \mu_n \le \mu_1$ is still required. The proof at line 693 uses Step 2 (*"steps 1 and 2 give $B_h = C_h = 0$ level by level, so $g_d = g_{d-1} = 1$"*), which needs $(1, h-1; h)$ to be paired. Without the gap condition, counterexamples with $t = 0$ and non-constant $g_n$ exist under the sign rule: in [check_extra.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_extra.py),
  - $\mu = (0, 1, 5)$ admits $g_0 = 1, g_1 = 1$ ($t = 0$), $g_2(Y) = 1 + c\, Y(Y + 1)$;
  - $\mu = (0, 1, 10, 100)$ admits $g_0 = g_1 = g_2 = 1$ ($t = 0$), $g_3(Y) = 1 + c\, Y(Y+1)(Y+10)$;
  - $\mu = (0, 1, 2, 3, 10)$ has a 2-dimensional $t = 0$ space ([check_thm28.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_thm28.py)).
  (Note also that the $t = 0$ induction uses $\deg B_h \le h$ for *all* $h \ge 1$ to kill $B_h$ from its $h + 1$ zeros at $-\mu_0, \dots, -\mu_h$, whereas the $t \neq 0$ proof only needs $\deg B_1 \le 1$ and $\deg B_2 \le 2$.)
- **Suggested repair:** Explicitly state that the $t = 0$ conclusion holds under the hypotheses of (a) or (b) (i.e. with the index rule, or with the sign rule *and* the gap condition $\mu_{n+1} - \mu_n \le \mu_1$).

### Problem 3 (Medium) — Worldsheet section: overclaim ("local operators commute"), false OPE for NS amplitudes, and sign slip in contour argument
- **Location:** [MULTIPARTICLE.md:711-720](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:711)
- **Why:** Three distinct errors/overclaims appear in these ten lines:
  1. **Conflation of locality with OPE regularity (line 718):** Calling pairing *"the momentum-space form of 'local operators commute'"* is inaccurate. Local operators have single-valued / mutually local OPEs for **every** integer $2p_1 \cdot p_3 \in \mathbb{Z}$, including negative integers $K < 0$ where pairing **fails** (because the OPE is singular). Conversely, on the open-string boundary, $(z_1 - z_3)^K$ acquires $(-1)^K$ when $1$ and $3$ are exchanged along the boundary (anticommuting for odd $K > 0$), yet pairing still holds with a $+1$ sign. Pairing actually reflects **single-valuedness plus OPE regularity** (absence of polar terms when $1$ and $3$ meet, $K \in \mathbb{Z}_{\ge 0}$) together with Cauchy contour deformation on $\mathbb{CP}^1$.
  2. **OPE form fails for NS and free-$m^2$ amplitudes (lines 713, 720):** The section states $V_1(z_1)V_3(z_3) \sim (z_1 - z_3)^{2p_1\cdot p_3} \times (\text{integer powers} \ge 0)$ and asserts *"The same argument covers the Neveu-Schwarz (superstring-type) amplitudes."* For $0$-picture NS tachyon vertex operators $(p \cdot \psi) e^{ip \cdot X}$, the fermion contraction produces a singular $(z_1 - z_3)^{-1}$ factor: $V_1(z_1)V_3(z_3) \sim (z_1 - z_3)^{2p_1\cdot p_3}\big(\frac{p_1 \cdot p_3}{z_1 - z_3} + \text{reg}\big)$. Pairing still works at $K = 0$ only because the residue is proportional to $p_1 \cdot p_3 = -c_{13}/2$, which vanishes at $K = 0$ (or because one operator is in the $(-1)$-picture, as for $z_1$ in $A_6$). Furthermore, for free $m^2 \neq -1$ (bosonic) or $m^2 \neq -1/2$ (NS), the integrand is not a local CFT correlator of vertex operators $e^{ip\cdot X}$ (adjacent factors have exponent $Y_{i,i+2} - 1 \neq 2p_i \cdot p_{i+1}$).
  3. **Sign slip in contour orientation (line 715):** *"If nothing sits at infinity, the two contours are the same contour with opposite orientation. So the residues agree."* Two contours with opposite orientation yield integrals that are **negatives** of each other; the physical residues agree with a $+1$ sign only because of the second minus sign from the coordinate reversal $v = 1 - u \implies dv = -du$ (equivalently $\operatorname{Res}_{u=0} = -\operatorname{Res}_{u=1}$, and the $t$-channel residue is $-\operatorname{Res}_{u=1}$).
- **Suggested repair:** Replace "local operators commute" with "regularity (absence of singular terms) and single-valuedness of the $V_1 V_3$ OPE at $2p_1 \cdot p_3 \in \mathbb{Z}_{\ge 0}$"; note the $p_1 \cdot p_3 / (z_1 - z_3)$ cancellation for $0$-picture NS vertex operators (and that the CFT interpretation is at the critical mass, while the algebraic contour identity holds for free $m^2$); include the $du = -dv$ sign in the contour bullet.

### Problem 4 (Medium) — Corollary 29: missing normalisation/monotonicity hypotheses, H1-vs-P1 mismatch at massless level 1, and P3 unspecified for general masses
- **Location:** [MULTIPARTICLE.md:666](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:666), [MULTIPARTICLE.md:695-697](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:695)
- **Why:**
  1. **Normalisation & monotonicity:** Corollary 29 writes *"masses$^2$ $m^2 + \kappa \mu_n$ with unknown $\kappa > 0$ and $\mu_n$"* without stipulating $0 = \mu_0 < \mu_1 < \mu_2 < \dots$ (infinitely many) and $\mu_1 = 1$, yet concludes **$m^2 = -\kappa$**. Without $\mu_1 = 1$, rescaling $\kappa \to \lambda \kappa, \mu_n \to \mu_n/\lambda$ leaves all masses unchanged and yields $m^2 = -\kappa \mu_1$.
  2. **H1 vs P1 mismatch (massless level 1):** Hypotheses (S) of Theorem 28 invoke **H1–H4**, and H1 ([MULTIPARTICLE.md:42, 90](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:42)) explicitly restricts every level $n \ge 1$ to *massive* symmetric traceless tensors, excluding $m^2 = -1$. Yet Corollary 29 applies Theorem 28 to conclude $m^2 = -\kappa$, where level 1 is **massless**. (Theorem 28's proof actually works under P1–P2, since Theorem 26 step 1 already proves the degree bound for massless transverse states, so this is a fixable hypothesis mismatch.)
  3. **Meaning of P3 before spacing is proved:** Theorem 26's P3 defines six-point pairing via *"constants $c_{ij}$ are integers $\le 0$"*, which is not meaningful for arbitrary real $\mu_n$ prior to applying Theorem 28. Corollary 29 adds *"five-point pairing by the sign rule at all levels"* without saying that P3 at six points is also taken with the sign rule (or equivalently imposed once the spacing is fixed by Theorem 28 and rescaled to $\kappa \mu_1 = 1$).
- **Suggested repair:** In (S), replace "H1–H4" by "P1–P2 (at five points, allowing massless levels as in Theorem 26)". In Corollary 29, specify $0 = \mu_0 < \mu_1 = 1 < \mu_2 < \dots$ (infinitely many) and state that P3 uses the sign rule (reducing to integer pairing once Theorem 28 gives $\mu_n = n$).

### Problem 5 (Minor/Medium) — Theorem 30 Definition: incomplete specification of $c_{ij}$ and the Pfaffian
- **Location:** [MULTIPARTICLE.md:728](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:728)
- **Why:** The text defines $A_6$ as *"$\prod z_{ij}^{-c_{ij}}$ times the Pfaffian of $c_{ij}/z_{ij}$, with $c_{13} = Z_{13} + Z_{24} - Z_{14} + 1$ and its images."* This omits two distinct classes of $c_{ij}$ that are **not** cyclic images of $c_{13}$:
  - adjacent pairs: $c_{i, i+1} = -Z_{i, i+2}$,
  - opposite pairs (distance 3): $c_{i, i+3} = Z_{i, i+3} + Z_{i+1, i+4} - Z_{i, i+4} - Z_{i+1, i+3} - 1$ (note the **$-1$**, opposite in sign to $+1$ in $c_{13}$).
  It also omits that the Pfaffian is taken over the **$4 \times 4$** submatrix (e.g. $\{2, 3, 4, 5\}$ after super-Möbius fixing $z_1 = 0, z_5 = 1, z_6 = \infty$ and $\theta_1 = \theta_6 = 0$), not over all six punctures.
- **Suggested repair:** Explicitly write all three formulas ($c_{i,i+1}$, $c_{i,i+2}$, $c_{i,i+3}$) and specify the gauge-fixed integral and $4 \times 4$ Pfaffian over $\{2,3,4,5\}$.

### Problem 6 (Minor) — Theorem 30(b): unspecified normalisation of $b$, and below-threshold kinematics for $m^2 > 1/6$
- **Location:** [MULTIPARTICLE.md:736-738](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:736)
- **Why:**
  1. The text calls $b$ *"the relative momentum of the pair"* without stating $b = \vec{p}_1 - \vec{p}_2$ (whereas Theorem 1 at [MULTIPARTICLE.md:55](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:55) defined $k = (p_1 - p_2)/2$). Using $b/2$ rescales $|A, u\rangle$ by $2$ and changes the vector $y = |A,1\rangle - a^2|A,u\rangle - \cdots$. Also, the overall factor $-1/4$ in $\langle y, y \rangle$ depends on the exact normalisation of $A_6$ with $c_{ij}$ (whereas $A_4$ was only specified "up to a constant").
  2. For $m^2 > 1/6$ (where $M_1^2 = m^2 + 1/2 < 4m^2$), $b^2 = \frac{1}{2} - 3m^2 + u^2/E_P^2$ is negative at $u = 0$; for $m^2 > (-5 + 2\sqrt{13})/6 \approx 0.3685$ (where $M_2 < M_1 + m$), $a^2 = -(12m^4 + 20m^2 - 9)/(16(m^2+2))$ is **negative**. Thus real rest-frame vectors $\vec{a}, \vec{b}$ do not exist above $m^2 = 1/6$. The proof is nevertheless still mathematically valid for **all** $m^2 > -1/2$, because $M_2^2 = m^2 + 2 > 0$ so the level-$2$ spin-$0$ Hilbert space is a real positive-definite $O(D-1)$ representation, the residue at $Z_{13} = -1, Z_{14} = -2$ is a real polynomial in $u \propto p_3 \cdot (p_1 - p_2)$, and the $O(D-1)$ spin-$0$ projection is a polynomial identity in $(a^2, b^2, u, u')$ (no $1/a^2$ singularity, even where $a^2 = 0$).
- **Suggested repair:** Define $b = \vec{p}_1 - \vec{p}_2$ explicitly and add one sentence noting that for $m^2 > 1/6$ the basis vectors $|A, 1\rangle, |A, u\rangle$ are defined algebraically via the real polynomial coefficients in $u \propto p_3 \cdot (p_1 - p_2)$ and the $O(D-1)$ invariant projection, remaining valid for all $m^2 > -1/2$.

### Problem 7 (Minor) — Theorem 28 exposition: $g_1(0) = 1$ asserted before the proof; "Limits" understates all-level counterexamples without the gap condition
- **Location:** [MULTIPARTICLE.md:672](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:672), [MULTIPARTICLE.md:705](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:705)
- **Why:**
  1. Line 672 writes *"Let $1 - tY$ be the residue of $A_4$ at level $1$, with $A(\phi\phi\phi) = 1$."* Fixing $A(\phi\phi\phi) = 1$ alone gives $g_0 = 1$ and $g_1(Y) = c_0 - tY$; $c_0 = 1$ follows from four-point pairing at $(1, 0; 0)$ (Step 2 at $h = d = 0$), not from $A(\phi\phi\phi) = 1$ alone.
  2. Line 705 says *"Without [the gap condition] the sign rule allows other spectra at low levels: masses $0, 1, 5/2, 4$ pass at levels $\le 3$."* In fact, $0, 1, 5/2, 4$ fails at level $4$ if extended to $0, 1, 5/2, 4, 11/2$ ([check_thm28.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_thm28.py)), whereas **the Coon spectrum $\mu_n = (q^n - 1)/(q - 1)$ for every $q > 1$** satisfies all-level five-point sign-rule pairing (with the dropped-factor BCR residues, since $\mu_h \le \mu_a + \mu_d \implies a + d \ge h$ for all $q > 1$; only unitarity H1 fails for $q > 1$). Non-Coon lacunary spectra like $(0, 1, 10, 100)$ also admit $t \neq 0$ solutions at levels $\le 3$.
- **Suggested repair:** Note in one phrase that $g_1(0) = 1$ comes from four-point pairing $(1, 0; 0)$, and mention that Coon with any $q > 1$ gives an all-level non-unitary counterexample to dropping the gap condition at five points.

---

## What We Verified Ourselves and How

1. **Task 1 — Independent re-derivation and edge-case audit of Theorem 28:**
   - *Before* reading the proof of Theorem 28, we derived an independent proof using the top-$u^a$ coefficient $P_{a,h}(v) = [u^a] R_{a,h}$ and top-$x^a$ coefficient $Q_{a,d}(v) = [x^a] R_{a,d}$, assuming $L_a = [Y^a] g_a(Y) \neq 0$ for all $a$: under the index rule, $Q_{a,d}$ has $d$ forced zeros $-\mu_{a-d}, \dots, -\mu_{a-1}$, and collinearity of the linear polynomial $P_{a,a+1}$ at $0, -\mu_1, -\mu_2$ forces $\Delta_a / \Delta_{a-1} = \Delta_1 / \Delta_0 = q$ (Coon spectrum); under the sign rule, $d = 0$ automatically forces strict monotonicity $\mu_0 < \mu_1 < \dots$, general $d$ forces $\mu_{k+d+1} > \mu_k + \mu_d$, and just the single gap inequality $\mu_2 \le 2\mu_1$ suffices by induction to force $\mu_n = n \mu_1$.
   - We then checked the written proof of Theorem 28 line by line. Remarkably, the written proof (using only $R_{1h}$ and a two-flip recurrence) needs **only $t \neq 0$** (no non-vanishing at levels $n \ge 2$) and no silent non-vanishing assumptions beyond $t \neq 0$ and strict monotonicity $0 = \mu_0 < \mu_1 < \dots$ in (S). Every algebraic identity in Steps 1–6 was verified by hand.
   - Using [check_thm28.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_thm28.py) and [check_extra.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_extra.py) (exact finite-field and rational SymPy solves), we tested 19 spectra covering non-monotone (Coon $q = -1/2, -2$; $(0,1,1/2,3/2)$; $(0,1,2,1/2)$), degenerate ($(0,1,1,2)$, $(0,1,2,2)$), accumulating (Coon $q = 1/2, 9/10$; $(0,1,10,10.5,10.75,10.875)$), finite ($N=2$ arbitrary $\mu_2$; finite Coon $q = 9/10, N=4$ passes the sign rule!), large first gap ($(0,1,1.1,1.2,1.3)$), and large later gaps (Coon $q = 2$, $(0,1,5/2,4)$, $(0,1,5/2,4,11/2)$, $(0,1,2,3,9/2)$, $(0,1,2,3,10)$, $(0,1,10,100)$). This confirmed all hypotheses of (S) are used as claimed for $t \neq 0$, and uncovered Problem 2 ($t = 0$ without the gap condition).

2. **Task 2 — Corollary 29 circularity check:**
   - Traced the dependency graph: Theorem 28(b) uses only five-point sign-rule pairing + degree bound + $t \neq 0$ + no gap larger than the first $\to$ proves $\mu_n = n \mu_1$ without invoking Theorem 26. Rescaling units by $\kappa \mu_1$ then lands cleanly in Theorem 26's hypotheses, yielding $m^2 = -\kappa \mu_1$ and $D \le 26$. No logical circularity exists, subject to the hypothesis repairs in Problem 4.

3. **Task 3 — Baker-Coon-Romans five-point residues (arXiv:2311.04130):**
   - Re-derived the double residue at $\sigma_{13} = q^a, \sigma_{14} = q^h$ from first principles from the BCR double-sum representation, confirming the formula in `spectrum.py` and the $q^{a+h}$ pole-residue factor.
   - Tested independently in [check_bcr.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_bcr.py) using exact rational arithmetic at 7 values $q \in \{1/2, 2/3, 3/2, 2, 3, -1/2, -2\}$ for all $0 \le a, d, h \le 4$: dropping $q^{a+h}$ yields exact pairing iff $a + d \ge h$ in all 7 cases (even negative $q$), while keeping $q^{a+h}$ yields ratio $q^{a-d}$ for $a + d \ge h$.

4. **Task 4 — Theorem 30 (six-point NS amplitude, pairing, level-2 spin-0 norm, $D \le 10$):**
   - Re-derived the 6-point NS worldsheet integral with free $m^2$ from scratch, verified Möbius weight $0$ at every puncture, verified factorisation at $Z_{14} = 0$ yields $+A_4(Z_{13}, Z_{24}) A_4(Z_{15}, Z_{46})$ with positive residues for $A_4 = -\Gamma(1+Z_{13})\Gamma(1+Z_{24})/\Gamma(1+Z_{13}+Z_{24})$, and verified all signs of the residues and mirror-image inner products $\langle A | A' \rangle$ and $\langle A | B' \rangle$.
   - Independently implemented two separate coordinate charts in [check_ns.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns.py) and verified all 54 pairings $(a, d, h, b) \in \{1,2,3\}^2 \times \{0,1,2\} \times \{1,2\}$: exact agreement iff $c_{13} = h + 1 - a - d \le 0$.
   - Computed the **exact symbolic** spin-0 Gram matrices $G_{AA}$ and $G_{AB}$ in **both $m^2$ and $D$** using full $O(D-1)$ averaging (retaining $\vec{b}_\perp$ and $\vec{b}'_\perp$) at $h = 0, 1, 2$ in [check_ns.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns.py):
     - $h = 0$: rank 1, strictly positive, $G_{AA} = G_{AB}$;
     - $h = 1$: rank 1, strictly positive for $m^2 > -1/2$, vanishing at $m^2 = -1/2$, $G_{AA} = G_{AB}$;
     - $h = 2$: $\langle y, y \rangle = -(1+2m^2)^3 (3+2m^2) / [4(5+2m^2)^2]$ identically in $m^2$ and $D$, strictly $D$-independent and strictly negative for all $m^2 > -1/2$, with $\det(G_{AA} - G_{AB}) = -(1+2m^2)^4 (3+2m^2) / [16(D-1)(5+2m^2)^2] < 0$.
   - Verified in [check_ns_compare.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns_compare.py) and [check_ns_detail.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns_detail.py) that `superstring.py`'s simplified rotation average (dropping $\vec{b}_\perp$) agrees identically with full $O(D-1)$ averaging at $(1, h, 1)$ because the residue is at most linear in $\vec{b}$ and $\vec{b}'$.
   - Verified by hand that at $m^2 = -1/2$, $A_4$ at $n = 2$ has residue $Z(Z-1) = (9x^2 - 1)/4$ with $D$-dimensional spin-0 coefficient $\propto 9/(D-1) - 1 \ge 0 \iff D \le 10$.
   - Decomposed the *full* residue of $A_6$ at $Z_{13} = Z_{15} = -1, Z_{14} = -2, m^2 = -1/2$ into all $O(D-1)$ irreps in [check_ns_mhalf.py](D:/Work/science/veneziano-critical-dimension/independent/review28_30/check_ns_mhalf.py), finding spin-1 coefficient $(10 - D)/[9(D - 2)]$.

5. **Task 5 — `Spectrum.lean`:**
   - Audited all 143 lines of [Spectrum.lean](D:/Work/science/veneziano-critical-dimension/lean/Spectrum.lean) by reading: `PairingData` accurately encodes Hypotheses (S) and Steps 1–2 (and uses only `deg1`, `deg2`), and `C_step`, `B1_eq`, `C2_eq`, `B2_eq`, `mass_step`, `coon`, `no_double`, `evenly_spaced` accurately match Steps 3–6 for $t \neq 0$. Also verified `product_dichotomy` (lines 135–143, which checks Theorem 26 step 3).

6. **Task 6 — Worldsheet explanation and novelty claims:**
   - Audited [MULTIPARTICLE.md:711-720](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:711) against 2D CFT / NS OPEs and contour integration (yielding Problem 3).
   - Checked novelty remarks in Theorems 28 and 30 against web literature summaries for arXiv:2210.12163, arXiv:2311.04130, and arXiv:2002.05419: the novelty claims in Theorems 28 and 30 are modest, appropriately hedged, and contain no clear overclaims.

---

## What We Did Not Check

- Did not build or type-check [Spectrum.lean](D:/Work/science/veneziano-critical-dimension/lean/Spectrum.lean) with `lake` / Lean (reading only, per instructions).
- Did not re-verify background Theorem 26, Theorem 2, `uniqueness.py`, or `sixpoint.py` (out of scope; taken as background).
- Did not inspect the original PDF of arXiv:2311.04130 directly to verify equation numbering "Eq. 3.5" (re-derived the BCR five-point double residue from first principles instead).
- Did not test six-point NS pairing for odd-even chord flips ($14 \leftrightarrow 35$, which involve two constants per opposite pair) or levels beyond $a, d \le 3, h \le 2, b \le 2$, nor the exploratory NS uniqueness solve mentioned in [MULTIPARTICLE.md:747](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md:747).
- Did not check the closed-string section being appended elsewhere in `MULTIPARTICLE.md`.

---

## Summary

The core mathematical results in Theorems 28–30 and Corollary 29 are **sound**, with independent symbolic and numerical checks confirming the main claims, though several repairs are needed:

- **Theorem 28** (*correct with repairs*): For $t \neq 0$, the proof is valid and economical (requiring only $t \neq 0$ and strict monotonicity, with no silent higher-level non-vanishing), and steps 3–6 are faithfully formalised in `Spectrum.lean`. However, the standalone **$t = 0$ clause** is false under the sign rule without the gap condition (counterexamples: $\mu = (0,1,5)$ and $(0,1,10,100)$), and Hypotheses (S) cite H1 (massive levels only), clashing with massless level 1 in Corollary 29.
- **Corollary 29** (*correct with repairs*): There is **no circularity** with Theorem 26 (Theorem 28(b) derives even spacing from five-point sign-rule pairing before invoking Theorem 26). However, the statement needs explicit $0 = \mu_0 < \mu_1 = 1 < \dots$ (else $m^2 = -\kappa\mu_1$), P1 instead of H1 in (S), and a sign-rule formulation of P3 before spacing is fixed.
- **Baker-Coon-Romans** (arXiv:2311.04130, *correct*): Independently re-derived and verified at 7 values of $q$ (including $q < 0$) that dropping $q^{a+h}$ gives pairing iff $a + d \ge h$, while keeping it gives ratio $q^{a-d}$. Notably, $q > 1$ Coon gives an all-level non-unitary counterexample to dropping the gap condition under five-point sign-rule pairing.
- **Theorem 30** (*correct with repairs*): Six-point NS pairing ($c_{13} \le 0$), the $D$-independent level-2 spin-0 norm $\langle y,y \rangle = -(1+2m^2)^3(3+2m^2)/[4(5+2m^2)^2]$ for all $m^2 > -1/2$, and the $m^2 = -1/2$ bound $D \le 10$ are verified symbolically in $m^2$ and $D$. However, there is a **major hypothesis/proof mismatch**: Theorem 30(b) assumes positivity only at $Z_{13}=Z_{15}=-1, Z_{14}=-2$, whereas the proof imports $D \le 10$ from $A_4$ at $n=2$ (and $m^2 \ge -1/2$ from $A_4$ at $n=1$, plus $Z_{13}=Z_{46}=-1$ for $\langle A|B\rangle$). Our full $O(D-1)$ irrep decomposition shows the **spin-1** coefficient of the stated $Z_{14}=-2$ residue at $m^2=-1/2$ is $(10-D)/[9(D-2)]$, so $D \le 10$ does hold from the stated residue too. The Definition of $A_6$ and the normalisation/below-threshold kinematics of $b, a^2$ also need minor fixes.
- **Worldsheet section** (*wrong/overclaimed in details*): Conflates OPE regularity ($K \ge 0$) with locality/commutativity ($K \in \mathbb{Z}$), states an OPE missing the $(p_1\cdot p_3)/(z_1-z_3)$ term for $0$-picture NS vertex operators, and omits the $du=-dv$ sign in the contour argument. Novelty claims in Theorems 28–30 are appropriately modest.
