# Independent Referee Report: Theorems 24 and 25

Target file: [MULTIPARTICLE.md](D:/Work/science/veneziano-critical-dimension/multiparticle/MULTIPARTICLE.md) (sections *"Which uniqueness conditions fail"* and *"A reason for pairing: no state in the crossed channel"*, lines 480–565).
Supporting scripts written for this review:
- [step1_independent.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/step1_independent.py)
- [step1_obstruction.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/step1_obstruction.py)
- [verify_fast.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/verify_fast.py)
- [check_k_ge_1.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/check_k_ge_1.py)

---

## 1. Overall Verdicts

### Theorem 24 — **TRUE (with minor repairable gaps in statement/proof)**
All four parts (a)–(d) are mathematically true, and the core proofs are sound and notably clean. As literally stated, there are three small repairable gaps:
1. The preamble does not state $m^2 > -1$, although H1 (*"massive symmetric traceless tensors"* at $n \ge 1$) and Theorem 14 (used in (c)–(d)) both require $m^2 > -1$.
2. In the proof of (b), the five-point degree bounds $\deg_{Y_{24},Y_{25}} R_{a,b} \le a$, $\deg_{Y_{25},Y_{35}} R_{a,b} \le b$ are asserted directly from spin $\le m$ without the short kinematic verification for the middle vertex $A_3(\Phi_a,\phi_3,\Phi_b)$, and the level-0 factorisation sign $g_0 = A_3(\phi\phi\phi) \in \{+1,-1\}$ is silently set to $+1$.
3. In the proof of (d), *"By (c) that sum is $\rho_1(Y_{24})/Y_{14}$"* needs $R_{1,m}=0$ for all $m \ge 1$ (same reason as (c), not only $m=1$) and analytic continuation from the spectator domain $\Omega_3$ of Eq. (S37) to $Y_{35}=0$.

**Strongest true version:** State $m^2 > -1$ explicitly in the preamble (matching H1 and Theorem 14), add the 3-line kinematic verification of the degree bounds and fix $A_3(\phi\phi\phi) = +1$ by $\phi \to -\phi$ (or carry $g_0 = \pm 1$), and note $R_{1,m} = 0$ for all $m \ge 1$ plus meromorphic continuation from $\Omega_3$ in (d).

### Theorem 25 — **GAP (repairable) in theorem statement/proof; WRONG claims in *"Reading"* and *"Limits"***
The algebraic core of Theorem 25(a) (residue sum on $\mathbb{P}^1$) and 25(b) (monodromy elimination $B = -(-1)^h B_- \sin(\pi c)/\sin(\pi Y_{24})$) is correct, but:
1. **Theorem 25(a)** as stated has a genuine order-of-limits gap in its second sentence: setting $Y_{24} = -d$ *before* taking the residue in $c$ of the crossed integral $B_-$ is **false** (concrete counterexample: $\Phi = 1, a = d = 0$ gives $1 \ne 0$; satellite at $a=1, d=0$ gives $0 \ne \pm 1$), because the $u \to 0$ pole $Y_{13} = -a$ collides with $c = -a-d+h$. The true statement takes $\operatorname{Res}_{c=-a-d+h} B_-(c-h-Y_{24}, Y_{24})$ at **generic $Y_{24}$** first, then evaluates at $Y_{24} = -d$ (obtaining $(-1)^{a+1}(r_0 - r_1)$).
2. **Theorem 25(b)** omits two regularity/scope hypotheses needed as stated: (i) $B_-$ has no pole divisor along $c = -K$ (i.e., no pole in $c$ at generic $Y_{24}$ and generic remaining spectators); (ii) $B$ is meromorphic with only simple poles at $Y_{13}=-a$ and $Y_{24}=-d$ and no other pole divisor through $(-a,-d)$; and (iii) to cover all flips of Theorem 24(b), the hypothesis must hold across all cyclic relabelings of the five legs (at $h = 0,1,2$).
3. **Surrounding text (*Reading* and *Limits*) contains concrete errors** (not part of the theorem statements, but directly falsifying the commentary):
   - **Wrong (fatal to bullet 3 of *Limits*):** *"Excluding tachyons is not enough at $m^2 = 0$. With only the loci $K \ge 1$, the equations at $r = 1/2$ stay consistent at levels $\le 3$."* In exact rational arithmetic, full five-point pairing ($Q_+$ and $Q_-$) restricted to $K \ge 1$ already **fails at level 3** for $r = 1/2$ (both with H4 and without H4, and for every tested $r \ne 0$). Moreover, even single-constant ($Q_+$ only) $K \ge 1$ loci—the restricted set actually tested by `pairing.py`—**fail at level 4** for $r = 1/2$ (while remaining consistent at $r = 0$).
   - **Wrong (satellite example in *Reading*):** For $B(Y_{13}+1, Y_{24}+1)$, $B_-$ does **not** have *"exactly the forbidden pole at $K = 1$"*; it also has a pole at $K = 0$ ($c = 0$) with residue $+Y_{24} \not\equiv 0$ (which merely vanishes at the collision $Y_{24} = 0$).
   - **Self-contradictory for $m^2 \notin \{-1,0\}$ (*Reading* gloss):** For $B = \Gamma(Y_{13})\Gamma(Y_{24})/\Gamma(c)$, Theorem 25(b) uniquely forces $B_- = -\Gamma(Y_{13})\Gamma(1-c)/\Gamma(1-Y_{24})$, whose poles at $c = 1, 2, \dots$ lie at $\text{mass}^2 = 2m^2 + 1, 2m^2 + 2, \dots \notin \{m^2 + n\}$ whenever $m^2 \notin \mathbb{Z}$. And at $m^2 = 0$, $B_-$ is the mixed-ordering Z-theory amplitude $Z(1234\mid 2134)$, not the single-ordering amplitude $A(2134)$ (which has a $\phi$ pole at $c = 0$ and fails 25(b)'s monodromy).

**Strongest true version of Theorem 25:**
- **(a)** Let $B(Y_{13},Y_{24}) = \int_0^1 du\,u^{Y_{13}-1}(1-u)^{Y_{24}-1}\Phi(u)$ with $\Phi$ polynomial, and $B_-(Y_{13},Y_{24}) = \int_0^\infty dx\,x^{Y_{13}-1}(1+x)^{Y_{24}-1}\Phi(-x)$. For integers $a, d \ge 0$, setting $r_0 = \operatorname{Res}_{Y_{13}=-a} B|_{Y_{24}=-d}$ and $r_1 = \operatorname{Res}_{Y_{24}=-d} B|_{Y_{13}=-a}$, one has
  $$r_0 - r_1 = -\operatorname{Res}_{u=\infty}\!\left(u^{-a-1}(1-u)^{-d-1}\Phi(u)\,du\right) = (-1)^{a+1}\left.\left(\operatorname{Res}_{c = -a-d+h} B_-(c-h-Y_{24}, Y_{24})\right)\right|_{Y_{24}=-d},$$
  where the residue in $c$ is taken at generic $Y_{24}$ before specializing to $Y_{24} = -d$ (and equals $0$ when $B_-$ has no pole at $c = -a-d+h$ at generic $Y_{24}$).
- **(b)** Let $B, B_-, B_+$ be meromorphic functions of $(Y_{13}, Y_{24})$ (and generic spectators) such that $B$ has only simple poles on $Y_{13}=-a$ and $Y_{24}=-d$ (with no other pole divisor passing through $(-a,-d)$), obeying $B + e^{\pm i\pi Y_{13}} B_- + e^{\mp i\pi(Y_{24}+h)} B_+ = 0$ for an integer $h \ge 0$. If $B_-(c-h-Y_{24}, Y_{24})$ has no pole at $c = -K$ ($K \in \mathbb{Z}_{\ge 0}$) for generic $Y_{24}$, then $B = 0$ identically along the line $c = -K$, so $r_0 = r_1$ at every collision $a + d = h + K$ ($a, d \ge 0$). Applied to $A_4$ ($h=0$) and to $\operatorname{Res}_{Y_e = -h} A_5$ across all five cyclic orderings ($h=1,2$), this covers every flip used in Theorem 24(b).

---

## 2. Step 1 Independent Derivation (Performed Before Reading Proofs)

Before reading lines 494–565 of `MULTIPARTICLE.md`, we read only the statement of Theorem 24 (lines 480–493), hypotheses H1–H4 (lines 38–47), and the pairing definition in `2610.01101`, derived the five-point degree bounds from factorisation, and solved the exact linear system over $\mathbb{Q}(r)$ and at rational $r \in \{0, 1/2, 1, -1/2, -3/4, 2\}$ in [step1_independent.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/step1_independent.py) and [step1_obstruction.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/step1_obstruction.py):

- **Degree bounds derived from H1–H4:** Positivity of norms + $\deg \rho_m = m$ forces every level-$m$ state coupling to $\phi\phi$ to have spin $j \le m$. At five points, on $(Y_{13},Y_{14}) = (-a,-b)$, all dot products among $P = p_1+p_2$, $Q = p_4+p_5$, $p_3 = -P-Q$ are constants; the outer vertices supply $k_L^{\otimes j_I}$, $k_R^{\otimes j_J}$ with $k_L\cdot Q = \tfrac12 Y_{24} + \text{const}$, $k_R\cdot P = -\tfrac12 Y_{35} + \text{const}$, $k_L\cdot k_R = \tfrac12 c_{24} - \tfrac14 Y_{24} - \tfrac14 Y_{35} + \text{const}$, $k_L\cdot P = k_R\cdot Q = 0$, $k_L^2, k_R^2 = \text{const}$. Hence $\deg_{Y_{24},c_{24}} R_{a,b} \le a$ and $\deg_{Y_{35},c_{24}} R_{a,b} \le b$. Level-0 factorisation gives $R_{a,0} = s_0 \rho_a(Y_{24})$ and $R_{0,b} = s_0 \rho_b(Y_{35})$ with $s_0 = A_3(\phi\phi\phi) \in \{+1, -1\}$.
- **Levels $\le 1$ (with $c_{ij} = 0$ included):** Unique solution exists for every $r > -1$ and both $s_0 = \pm 1$:
  $$R_{1,1}(p,q,c) = s_0\left(1 + \frac{c - p - q + pq}{r + 1}\right).$$
- **Levels $\le 2$ (with $c_{ij} = 0$ included):**
  - With H4 (27 unknowns, 186 equations), for both $s_0 = +1$ and $s_0 = -1$: `linsolve` over $\mathbb{Q}(r)$ returns `EmptySet`. Computing the exact left nullspace of $A$ yields 10 nonzero obstructions, all proportional to $\frac{r}{(r+1)(r+2)}$, with numerator GCD equal to $r$. Thus over all $r > -1$, a solution exists **if and only if $r = 0$** (where it is unique, `dim = 0`).
  - Without H4 (5 independent charts, 175 unknowns, 950 equations), for both $s_0 = \pm 1$: `EmptySet` over $\mathbb{Q}(r)$; unique solution (`dim = 0`) at $r = 0$; empty at $r \in \{1/2, 1, -1/2, -3/4, 2\}$.
- **Levels $\le 2$ WITHOUT $c_{ij} = 0$ (strictly negative $c_{ij} \le -1$ only):** 5-parameter family of solutions exists for **every** $r > -1$ (both $s_0 = \pm 1$). Hence including $c_{ij} = 0$ is indispensable at level 2.

---

## 3. Verdict Table (Items a–j)

| Item | Topic | Verdict | Summary |
|---|---|---|---|
| **a** | Pairing definition vs `2610.01101` | **GAP (repairable)** | $Y$-shift preserves $Y_{i,i+1}=0$ and $c_{ij}=-2p_i\cdot p_j$; $c_{ij}=0$ IS included in `2610.01101`, so its use in 24(b),(c) is legitimate. Summary omits common-channel residues $S$, one-rectangle-at-a-time rule, and generic spectators; proofs use the right points. |
| **b** | Theorem 24(a) | **CORRECT** | Exact Gamma identity for all $r > -1$ and $0 \le a \le k$; matches `2302.12263` Eq. (8). |
| **c** | Theorem 24(b) degree bounds | **GAP (repairable)** | Bounds do follow from H1–H4 (with $m^2 > -1$), but proof omits the kinematic check on $A_3(\Phi_a,\phi_3,\Phi_b)$ and drops the sign $g_0 = A_3(\phi\phi\phi) = \pm 1$. |
| **d** | Theorem 24(b) both $s(0)$ values | **CORRECT** | Every flip, locus, level ($\le 2$), and $\rho_{d-j}(-2) = \rho_2(-d+j)$ is exact; no circularity; valid for $-1 < r < 0$ (modulo $g_0 = \pm 1$ from (c)). |
| **e** | Theorem 24(c), $r = 0$ included | **CORRECT** | Every pentagon triangulation has a triangle with both chords, so $R_{1,1} \equiv 0$ in Theorem 14 for all $r \ge 0$ (incl. $r=0$), violating the legitimate $c_{13}=0$ flip to $\rho_1(Y_{25}) \ne 0$. |
| **f** | Theorem 24(d) | **CORRECT** | Crossing-spin bound holds for all $n$ (on maximal residues $y_i=0$ and $e'$ crosses only $e$). Regge (S38) contradiction is valid (minor wording notes: all $m \ge 1$, analytic continuation from $\Omega_3$). |
| **g** | Condition table vs papers | **WRONG** | Row 3 (*Unsubtracted dispersion relation*, `2605.11084`) misstates the paper's Eq. (5) and its status for $r > 0$. Rows 4, 6, 8 have omissions/imprecisions. |
| **h** | Theorem 25(a) | **GAP (repairable)** | First identity $r_0 - r_1 = -\operatorname{Res}_{u=\infty}\omega$ is exact. Second claim (crossed integral residue in $c$) is **false** if $Y_{24}=-d$ is set before taking $\operatorname{Res}_c$; true only if $\operatorname{Res}_c$ is taken at generic $Y_{24}$ first, then evaluated at $Y_{24}=-d$. |
| **i** | Theorem 25(b) | **GAP (repairable)** | Monodromy with $h$-shift, algebra $B = -(-1)^h B_-\sin(\pi c)/\sin(\pi Y_{24})$, vanishing on $c=-K$, and coverage of 24(b) all work; statement needs explicit regularity/simple-pole hypotheses and cyclic-relabeling scope. |
| **j** | *Reading* & *Limits* paragraphs | **WRONG** | Three errors: (1) *Limits* bullet 3 ("$K \ge 1$ stays consistent at levels $\le 3$", "Excluding tachyons is not enough at $m^2=0$") is **false** (full $K\ge 1$ fails at level 3; single-constant $K\ge 1$ fails at level 4); (2) satellite $B_-$ has a pole at $K=0$ as well as $K=1$; (3) *Reading* physical gloss contradicts $B_-$'s spectrum for $m^2 \notin \{-1,0\}$ and conflates $Z(1234\mid 2134)$ with $A(2134)$ at $m^2=0$. |

---

## 4. Detailed Findings (Items a–j)

### (a) Pairing definition vs `2610.01101` — **GAP (repairable)**
- **Text concerned** (lines 485–486): *"Two crossing chords have poles $Y_e = -a$ and $Y_f = -d$. Where the constants $c_{ij} = Y_{ij} + Y_{i+1,j+1} - Y_{i,j+1} - Y_{i+1,j}$ joining an opposite pair of sides of their quadrilateral are integers $\le 0$ and the two poles meet, the two residues must be equal."*
- **What is right:**
  - *Shift for $m^2 \ne 0$:* Since $X_{i,i+1} = p_i^2 = -m^2$, we have $Y_{i,i+1} = X_{i,i+1} + m^2 = 0$, matching `2610.01101`'s $X_{i,i+1} = 0$. For every non-adjacent pair $(i,j)$, the four terms in $c_{ij}$ have two pluses and two minuses, so the $+m^2$ shift cancels identically: $c_{ij}^Y = c_{ij}^X = -2p_i\cdot p_j$.
  - *Is $c_{ij} = 0$ included?* **Yes.** `2610.01101` explicitly specifies $c_{ij} = -k_{ij}$ with $k_{ij} \in \mathbb{Z}_{\ge 0}$ (Eq. (6), Eq. (11), p. 2 right col., p. 3 *"The single-cell $k=0$ pairings"*, Fig. 1(a) $c_{14}=0$, Eq. (S3), and Eq. (S43) $(1-t+\delta z_j-\delta z_i)^{k_{ij}}$ which is $1$ at $k_{ij}=0$). Therefore every use of $c_{ij}=0$ in 24(b) and 24(c) is fully legitimate under `2610.01101`.
  - *Comparison points in proofs:* In 24(a), (b), and (c), residues are compared at the exact loci of `2610.01101` Eq. (S3).
- **Problem (severity: wording / repairable):** The 2-sentence summary omits that (i) for $n \ge 5$, one first takes maximal residues in the $n - 4$ common channels $S$ of $T = S \cup \{e\}$ and $T' = S \cup \{f\}$ at fixed levels $h_s \ge 0$ (at generic kinematics before specializing), (ii) only one opposite pair $Q \in \{Q_+, Q_-\}$ is set to integers $\le 0$ at a time with remaining independent variables generic, and (iii) $a, d \ge 0$ with collision condition $a + d = h_Q + \sum_{(i,j)\in Q}(-c_{ij})$.
- **Repair:** Add one sentence specifying the common channels $S$ at fixed levels $h$, generic remaining kinematics, and the collision relation $a + d = h_Q + \sum_Q (-c_{ij})$.

### (b) Theorem 24(a) — **CORRECT**
- **Text concerned** (line 496): *"$\rho_a(a-k) = \Gamma(1+r+k)\Gamma(1+r)/(\Gamma(1+r+k-a)\Gamma(1+r+a))$ is unchanged by $a \to k-a$. (This is Eq. (8) of arXiv:2302.12263.)"*
- **Verification:** Since $(1-(a-k)+r)_a = (1+r+k-a)_a = \Gamma(1+r+k)/\Gamma(1+r+k-a)$ and $(1+r)_a = \Gamma(1+r+a)/\Gamma(1+r)$, all four Gamma arguments are $\ge 1+r > 0$ for $r > -1$ and $0 \le a \le k$. Symmetry under $a \leftrightarrow k-a$ gives $\rho_a(a-k) = \rho_{k-a}(-a)$, which is four-point pairing on $c_{13} = Y_{13} + Y_{24} = -k$ (and matches `2302.12263` Eq. (8) $R_n(n-k') = R_{n-k'}(n)$ with $k = 2n - k'$).

### (c) Theorem 24(b) degree bounds — **GAP (repairable)**
- **Text concerned** (lines 488, 498–500): *"Let $r > -1$ and let $A_4$ be the family amplitude, with a positive-norm spectrum... By positivity a level-$m$ state that couples to $\phi\phi$ has spin $\le m$, since $\deg \rho_m = m$. At five points both chords of a triangulation cut off a pair $\phi\phi$. So the residue $R$ at $(Y_{13},Y_{14})=(-a,-b)$ has total degree $\le a$ in $(Y_{24},Y_{25})$ and $\le b$ in $(Y_{25},Y_{35})$. Exact factorisation at level 0 gives $R = \rho_a(Y_{24})$ for $b=0$."*
- **Problems (severity: repairable):**
  1. *Missing $m^2 > -1$ hypothesis:* H1 stipulates *"massive symmetric traceless tensors"* for $n \ge 1$ (so $M_n^2 = m^2 + n > 0$, i.e. $m^2 > -1$), and the massive spin-$j$ projectors require $M_n^2 > 0$. Theorem 24's preamble omits $m^2 > -1$.
  2. *Unjustified step for the middle vertex:* Spin $\le a$ in $13$ and $\le b$ in $14$ does not automatically explain why the middle vertex $A_3(\Phi_I(P), \phi_3, \Phi_J(Q))$ and projectors $\Pi_{j_I}(P), \Pi_{j_J}(Q)$ add no higher powers of $Y_{24}, Y_{25}, Y_{35}$ (`2610.01101` p. 2–3 explicitly warns that the crossing-spin bound is *"motivated, but not implied, by $J \le m_e$"* in general).
  3. *Omitted sign $g_0 = A_3(\phi\phi\phi) \in \{+1, -1\}$:* $\rho_0 = 1$ gives $g_0^2 = 1$, not $g_0 = +1$. Under $\phi \to -\phi$, $A_4$ is invariant while $A_5$ and $R_{a,0} = g_0\rho_a(Y_{24})$ flip sign.
- **Repair:** (1) State $m^2 > -1$ in Theorem 24 (matching H1 and Theorem 14). (2) Insert the 3-line kinematic proof from Section 2 above: all invariants of $(P, Q, p_3)$ are constants on $P^2 = -(m^2+a), Q^2 = -(m^2+b), p_3^2 = -m^2$; the outer vertices give $k_L^{\otimes j_I}, k_R^{\otimes j_J}$ with $k_L\cdot P = k_R\cdot Q = 0$, $k_L^2, k_R^2$ constant, $k_L\cdot Q = \tfrac12 Y_{24} + \text{const}$, $k_R\cdot P = -\tfrac12 Y_{35} + \text{const}$, and $k_L\cdot k_R = -\tfrac12 Y_{25} + \tfrac14 Y_{24} + \tfrac14 Y_{35} + \text{const}$; parity-odd single-$\epsilon$ terms violate H2 meromorphy in $X_{ij}$, and products of two $\epsilon$'s reduce to polynomials of the same homogeneity in $k_L, k_R$. Thus $\deg_{Y_{24},Y_{25}} R_{a,b} \le j_I \le a$ and $\deg_{Y_{25},Y_{35}} R_{a,b} \le j_J \le b$. Note also that for the spin-$\le m$ step itself, the leading coefficient of $Y_{24}^{J_{\max}}$ in $\rho_m$ is $(-\tfrac12)^{J_{\max}} \sum_{j_\alpha=J_{\max}} g_\alpha^2/N_\alpha \ne 0$, which works even at $k_L^2 = 0$ ($m^2 = m/3$). (3) Fix $g_0 = +1$ by $\phi \to -\phi$ (or retain $g_0$ on both sides of $s(0)$ and cancel $g_0 \ne 0$).

### (d) Theorem 24(b) both values of $s(0)$ — **CORRECT**
- **Text concerned** (lines 501–506): Computation of $s(0) = 1/(1+r)$ and $s(0) = 2/(2+r)$ from $R_{2,1} = F(p,q,c)$.
- **Verification (every flip, locus, and sign):**
  - $\deg_{q,c} F \le 1$ and $\deg_{p,c} F \le 2$ force $F(p,q,c) = A(p) + B(p)q + s(p)c$ with $\deg s \le 1$.
  - *First value:* At $p = Y_{24} = 0$, flip $(13,14)_{2,1} \to (14,24)_{1,0}$ on single constant $c_{13} = Y_{13}+Y_{24}-Y_{14} = -2+0+1 = -1 \le 0$. Partner residue is $g_0 \rho_1(Y_{25}) = g_0 \rho_1(q-c)$, giving $s(0) = g_0/(1+r)$.
  - *Second value:* For $d \in \{1,2\}$ and $j \in \{0,1\}$, at $(Y_{13},Y_{14},Y_{24},Y_{25},Y_{35}) = (-2,-1,-d,-(d-j),0)$, all five levels lie in $\{0,1,2\}$. The three single-constant flips are:
    1. $(13,14)_{2,1} \to (14,24)_{1,d}$, common $14$ ($h=1$), $c_{13} = -(d+1) \in \{-2,-3\}$;
    2. $(14,24)_{1,d} \to (24,25)_{d,d-j}$, common $24$ ($h=d$), $c_{14} = -(1-j) \in \{-1,0\}$;
    3. $(24,25)_{d,d-j} \to (25,35)_{d-j,0}$, common $25$ ($h=d-j$), $c_{24} = -j \in \{0,-1\}$.
    Since maximal residues are polynomials, specializing generic spectator variables after each polynomial identity is valid. The endpoint is $R^{25,35}_{d-j,0}|_{Y_{13}=-2} = g_0 \rho_{d-j}(-2)$. By 24(a) with $k = d-j+2 \in \{2,3,4\}$ and $a = 2$, $\rho_2(-d+j) = \rho_{d-j}(-2)$.
  - Then $s(-d) = F(-d,0,0) - F(-d,0,-1) = g_0(\rho_2(-d) - \rho_2(-d+1))$ for $d=1,2$. Both sides are degree $\le 1$ in $d$, so $s(0) = g_0(\rho_2(0)-\rho_2(1)) = g_0(1 - r/(2+r)) = 2g_0/(2+r)$. Equating gives $2(1+r)=2+r \implies r=0$.
  - *No circularity;* only uses 24(a) and level-0 residues.
  - *Range $-1 < r < 0$:* All denominators $1+r > 0$ and $2+r > 1 > 0$; $\deg \rho_1 = 1$, $\deg \rho_2 = 2$; nothing fails for $-1 < r < 0$.

### (e) Theorem 24(c), including $r = 0$ — **CORRECT**
- **Text concerned** (lines 491, 507): *"The $A_5$ of Theorem 14 violates pairing already at levels $(1,1)$, for every $r \ge 0$, $r = 0$ included."*
- **Verification:** In Theorem 14's graph sum, every triangulation of a pentagon has three triangles, with the middle triangle containing both chords. Because *"no triangle has two sides in $J$"*, no term has both chords in $J$, while $p_b$ has poles only at level $0$ and $E$ is entire. Hence $R_{1,1} \equiv 0$ (indeed $R_{a,b} \equiv 0$ for all $a,b \ge 1$) for every $r \ge 0$, including $r = 0$ (where Theorem 14 constructs a non-Koba-Nielsen amplitude with $A_3(\Phi,\phi,\Phi') = 0$). The $13 \to 24$ flip at $p = Y_{24} = 0$ has $c_{13} = -1+0+1 = 0$ (legitimate in `2610.01101`) and requires $R_{1,1}|_{Y_{24}=0} = \rho_1(Y_{25}) = (1-Y_{25}+r)/(1+r) \not\equiv 0$.

### (f) Theorem 24(d) — **CORRECT**
- **Text concerned** (lines 492, 509–511): Crossing-spin bound for all $n$, and violation of Regge condition (S38) at $n = 5$.
- **Verification of crossing-spin bound:** For any triangulation $T$ and levels $\mathbf{m}$ at arbitrary $n$, only $S = T$ and $J = \{e \in T : m_e \ge 1\}$ can have poles on every $e \in T$ (if $J$ violates the no-two-sides-in-a-triangle rule, $R^T_{\mathbf{m}} \equiv 0$). When $J$ is valid, for every $e \in J$, all four sides of the quadrilateral formed by the two triangles adjacent to $e$ are boundary edges or chords in $T \setminus J$, so $y_1 = \dots = y_4 = 0$ on the maximal residue, giving $R^T_{\mathbf{m}} = \prod_{e\in J} \rho_{m_e}(Y_{e'})$. Each partner $e'$ crosses $e$ and no other chord of $T$, so $\deg_b R^T_{\mathbf{m}} = m_b$ for $b \in J$ and $0$ for $b \in T \setminus J$, meeting `2610.01101` Eq. (12) for all $n$.
- **Verification of (S38) contradiction:** In `2610.01101` Eqs. (S36)–(S39) at $n = 5$, holding $\eta = (Y_{24}, Y_{35}, c_{24}) \in \Omega_3 = \{0 < Y_{24}, Y_{35} < 1, c_{24} < 0\}$ fixed holds $Y_{25} = Y_{24}+Y_{35}-c_{24} > 0$ fixed while varying $w = Y_{14}$. Thus $f_1(Y_{14},\eta) = \operatorname{Res}_{Y_{13}=-1} A_5$ has poles in $Y_{14}$ only at $Y_{14} = -m$ ($m \ge 0$), and (S38) via Cauchy's formula (S39) forces $f_1 = \sum_{m \ge 0} R^{13,14}_{1,m}/(Y_{14}+m) = \rho_1(Y_{24})/Y_{14}$ on $\Omega_3$ (since $R^{13,14}_{1,m} = 0$ for all $m \ge 1$). Meromorphic continuation (H2) extends $f_1 \equiv \rho_1(Y_{24})/Y_{14}$ to all kinematics, contradicting the factorisation pole at $Y_{35} = 0$ with residue $R^{13,35}_{1,0} = \rho_1(Y_{25}) \not\equiv 0$.
- **Minor wording nits (severity: wording):** (i) *"By (c) that sum is $\rho_1(Y_{24})/Y_{14}$"* should note that the argument of (c) gives $R_{1,m} = 0$ for *all* $m \ge 1$, not just $m=1$; (ii) mention meromorphic continuation from $\Omega_3$ to $Y_{35} = 0$.

### (g) Condition table vs cited papers — **WRONG (Row 3 misstates `2605.11084`)**
- **Text concerned:** Table at lines 514–526.
- **Row 3 (`Unsubtracted dispersion relation | 2605.11084 | holds | holds (four-point condition)`) — WRONG (severity: repairable / factual misstatement):**
  - *Why it fails:* In `2605.11084` Eq. (5), the unsubtracted dispersion relation is $A(s,t) = -\frac{1}{st} + \int_{\Lambda^2}^\infty \frac{ds'}{\pi}\frac{\operatorname{Im} A(s',t)}{s'-s}$ at small fixed $t$ (specifically $|t| < \Lambda^2$, including $t = 0$ and small $t > 0$, required to expand around $t=0$ into Hausdorff moments in Eq. (6)) for the $1/(s+t)$-divided amplitude $A^{\text{WZ}}(s,t) = A_4^{\text{scalar}}/(s+t)$ with **no $u$-channel pole**.
  - *Concrete failure:* (a) For the scalar family $A_4$ itself (without $1/(Y_s+Y_t)$), the unsubtracted dispersion relation fails at $Y_t \le 0$: even at $r = 0$, $\rho_n(0) = 1$, so $\sum_{n\ge 0} 1/(Y_s+n)$ diverges at $Y_t = 0$, and for $Y_t < 0$ the amplitude grows as $Y_s^{|Y_t|}$. It holds only for $Y_t > 0$. (b) For the divided amplitude $A_4/(Y_s+Y_t)$ matching `2605.11084` Eq. (1)–(2), $r > 0$ produces a $u$-channel pole at $Y_s + Y_t = 0$ (since $A_4(Y,-Y) \ne 0$ by Proposition 23), violating Eq. (5).
  - *Repair:* State that the unsubtracted dispersion relation holds for the scalar $A_4$ only at $Y_t > 0$, whereas `2605.11084`'s Eq. (5) (for $A_4/(Y_s+Y_t)$ near $Y_t = 0$ without $u$-channel poles) **fails** at $r > 0$ because of the $Y_s+Y_t=0$ pole.
- **Row 4 (`Zero at Y_s + Y_t = 0 | 2605.11084, 2612.00152`) — incomplete (severity: wording):**
  - `2605.11084` has two separate proofs: (1) positivity + monodromy, and (2) positivity + hidden zero ($s+t=0$) + **5-point splitting** (Eq. (31), $A_5|_{X_{14}=X_{24}+X_{13}} = A_4 A_4$, absent from the table).
  - `2612.00152` assumes skinny zeros for *all* $N$ (from Gauge Theory Descent, Eq. (7)), not only at $N = 4$.
- **Row 6 (`Exponential softness | 2612.00152`) — understated (severity: wording):**
  - `2612.00152` assumes **maximal** exponential softness (saturating $\bar{h} \le 2\sqrt{\alpha g}$, Sec. III.C & IV.C), not merely exponential softness. (The verdict *"fails"* is still true: the $r/(st)$ power term in `2302.12263` Eq. (16) breaks exponential softness in both the physical region and the Euclidean region $s, t \to -\infty$.)
- **Row 8 (`Crossing-spin bound | 2610.01101 | holds | holds, all n`) — slightly loose (severity: wording):**
  - In the *"Family at $r > 0$"* column, *"holds"* is proved only at $n = 4$ and (under H1–H4) at $n = 5$; for arbitrary $n \ge 6$ extensions it is not automatic from H1–H4 (only shown for Theorem 14).
- **Rows 1, 2, 5, 7, 9, 10, 11:** Accurate (minor nit on Row 2: *"below $D_c$"* vs $\le D_c$; note on Row 7: Theorem 6's integral $A_n = \int_0^1 r w^{r-1} dw \int \Omega_n \prod f_w(U_X)^{Y_X}$ indeed has $0 < f_w \le 1$, positive weight for $r > 0$, and converges for all $Y_X > 0$, so complete monotonicity genuinely holds at $n = 4, 5$).

### (h) Theorem 25(a) — **GAP (repairable)**
- **Text concerned** (lines 538–539, 545–546): *"At $Y_{13}=-a, Y_{24}=-d$ the difference of the two residues is minus the residue of the integrand at $u = \infty$, the point where legs 1 and 3 meet. It is also, up to sign, the residue of the integral over the crossed range $(-\infty, 0)$ at its pole in $c$."* / *"Near $\infty$ the crossed integral is $\int du\, u^{c-h-2}(u^N \phi_0 + u^{N-1}\phi_1 + \dots)$, whose poles in $c$ have residues $\mp \phi_n$, the same coefficients."*
- **What is right:**
  - Setting $\omega = u^{-a-1}(1-u)^{-d-1}\Phi(u)\,du$, we have $r_0 = \operatorname{Res}_{Y_{13}=-a} B|_{Y_{24}=-d} = +\operatorname{Res}_{u=0}\omega$ and $r_1 = \operatorname{Res}_{Y_{24}=-d} B|_{Y_{13}=-a} = -\operatorname{Res}_{u=1}\omega$ (since $v = 1 - u \implies dv = -du$). Thus $\operatorname{Res}_{u=0}\omega + \operatorname{Res}_{u=1}\omega + \operatorname{Res}_{u=\infty}\omega = 0$ gives $r_0 - r_1 = -\operatorname{Res}_{u=\infty}\omega$ exactly.
  - Under $t = u/(u-1)$ (with $(z_1, z_2, z_3, z_L) = (t, 0, 1, \infty)$), $u = 0, 1, \infty$ map to $t = 0, \infty, 1$, so $u = \infty$ is indeed where legs 1 and 3 meet, and $u \in (-\infty, 0)$ maps to $0 < t < 1$, ordering $(213\dots)$.
- **Problem (severity: repairable, with concrete counterexample to literal reading):**
  - The crossed integral is $B_-(Y_{13}, Y_{24}) = \int_0^\infty dx\, x^{Y_{13}-1}(1+x)^{Y_{24}-1}\Phi(-x)$. Expressed in $(c, Y_{24})$ via $Y_{13} = c - h - Y_{24}$, $B_-$ has poles in $c$ from **both** $x \to \infty$ (at $c = h + 1 - N + n$) **and** $x \to 0$ (at $Y_{13} = -a \iff c = -a + h + Y_{24}$).
  - If one sets $Y_{24} = -d$ *first* (as *"At $Y_{13}=-a, Y_{24}=-d$... the residue of the integral over the crossed range $(-\infty,0)$ at its pole in $c$"* reads literally), the $x \to 0$ pole lands at $c = -a - d + h$ and destroys the equality!
  - **Concrete counterexamples (verified in [verify_all.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/verify_all.py)):**
    - $\Phi(u) = 1, h = 0, (a, d) = (0, 0)$: $r_0 - r_1 = 0$, whereas $B_-(c, 0) = \Gamma(c)\Gamma(1-c) = \pi/\sin(\pi c)$ has $\operatorname{Res}_{c=0} B_-(c, 0) = 1 \ne 0$.
    - Satellite $\Phi(u) = u(1-u), h = 0, (a, d) = (1, 0)$: $r_0 - r_1 = 1$, whereas $B_-(c, Y_{24}) = -\frac{\Gamma(c-Y_{24}+1)\Gamma(-1-c)}{\Gamma(-Y_{24})}$ vanishes identically at $Y_{24} = 0$, giving residue $0 \ne \pm 1$.
  - Additionally, in line 546, writing $u^{c-h-2}(u^N\phi_0 + \dots)$ on $(-\infty, 0)$ ignores the branch of $u < 0$ and hides that $\phi_n = \phi_n(Y_{24})$ depends on $Y_{24}$ (coming from $(1 - 1/u)^{Y_{24}-1}\Phi(u)$).
- **Repair:** State explicitly that one takes $\operatorname{Res}_{c = -a-d+h} B_-(c-h-Y_{24}, Y_{24})$ at **generic $Y_{24}$** (isolating the $x \to \infty$ pole and giving $0$ if there is no such pole), and *then* evaluates that polynomial in $Y_{24}$ at $Y_{24} = -d$. With $x = -u$, $\operatorname{Res}_{c=-a-d+h} B_-|_{Y_{24}=-d} = (-1)^{a+1}(r_0 - r_1)$ (verified symbolically for $0 \le a, d \le 3$ across $\Phi = 1$, satellite, and 5-pt $h=1$ string residue in [verify_fast.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/verify_fast.py)).

### (i) Theorem 25(b) — **GAP (repairable)**
- **Text concerned** (lines 540–543, 547–548): Disc monodromy with $h$-shift, elimination to $B = \pm B_- \sin(\pi c)/\sin(\pi Y_{24})$, vanishing on $c = -K$, equal residues at collisions, and coverage of 24(b).
- **Verification:**
  - *Exact form with $h$-shift:* Taking $\operatorname{Res}_{Y_{14}=-h}$ of the 5-point disc monodromy relation drops $A_5(23415)$ (legs 4, 5 non-adjacent, no pole in $14$) and leaves $B + e^{\pm i\pi Y_{13}} B_- + e^{\mp i\pi(Y_{24}+h)} B_+ = 0$ (using $s_{12}+s_{13} = Y_{14}-Y_{24} = -(Y_{24}+h)$ at $m^2=0$, or the $Y$-variable Koba-Nielsen phases). Since $h \in \mathbb{Z}$, $e^{\mp i\pi(Y_{24}+h)} = (-1)^h e^{\mp i\pi Y_{24}}$.
  - *Algebra:* Subtracting gives $\sin(\pi Y_{13}) B_- = (-1)^h \sin(\pi Y_{24}) B_+$, and substituting back gives $B = -(-1)^h B_- \sin(\pi c)/\sin(\pi Y_{24})$ with $c = Y_{13}+Y_{24}+h$ (verified symbolically in [verify_fast.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/verify_fast.py)).
  - *Special $B_+$ or $Y_{24}$:* Since the monodromy equations hold as identities of meromorphic functions, $B_+$ is eliminated identically at generic $(Y_{13}, Y_{24})$, so no separate pole condition on $B_+$ is needed. If $B_-(c-h-Y_{24}, Y_{24})$ has no pole divisor along $c = -K$ (finite at generic $Y_{24}$), then along the line $Y_{13} = -a+u, Y_{24} = -d-u$ ($a+d = h+K$), for $0 < |u| < 1$ we have $\sin(\pi Y_{24}) = (-1)^{d+1}\sin(\pi u) \ne 0$ and $B_-$ is finite (even though $B_-$ has poles at $Y_{13}=-a$, i.e. $u = 0$!), while $\sin(\pi c) = 0$. Hence $B(-a+u,-d-u) \equiv 0$.
  - *Vanishing $\implies$ equal residues:* If $B$ is meromorphic with only simple poles on $Y_{13}=-a$ and $Y_{24}=-d$ and no other pole divisor passing through $(-a,-d)$, then $(Y_{13}+a)(Y_{24}+d)B = c_{00} + c_{10}(Y_{13}+a) + c_{01}(Y_{24}+d) + \dots$ is holomorphic near $(-a,-d)$, so $B(-a+u,-d-u) = -c_{00}/u^2 + (c_{01}-c_{10})/u + O(1) \equiv 0 \implies c_{00} = 0$ and $c_{01} = c_{10}$, i.e. $r_0 = r_1$.
  - *Coverage of 24(b):* Every flip used in 24(b) (including 24(a) at $h=0$) is a single-constant flip locus with $K \ge 0$, across cyclic relabelings of the five legs ($13\to 24$ at $h=1$, $14\to 25$ at $h=d$, $24\to 35$ at $h=d-j$).
- **Problems (severity: repairable):** The statement does not explicitly say (i) *"no pole at $c=-K$ at generic $Y_{24}$ (and generic spectators)"*, (ii) that $B$ has only simple poles on $Y_{13}=-a$ and $Y_{24}=-d$ and no other pole divisor through $(-a,-d)$ (without this, e.g. $B = (c+K)/((Y_{13}+a)^2(Y_{24}+d))$ vanishes on $c=-K$ without simple poles), and (iii) that covering 24(b) requires applying 25(b) to all cyclic relabelings of the five legs (at $h=0,1,2$).
- **Repair:** Add those three explicit qualifiers to 25(b).

### (j) *Reading* and *Limits* paragraphs — **WRONG**
- **Problem 1 — WRONG (severity: fatal to *Limits* bullet 3):**
  - *Sentence concerned* (line 560): *"**Excluding tachyons is not enough at $m^2 = 0$.** With only the loci $K \ge 1$, the equations at $r = 1/2$ stay consistent at levels $\le 3$. With $K = 0$ included they fail at level 2."*
  - *Why it fails & concrete counterexamples (exact rational arithmetic over $\mathbb{Q}$, [verify_fast.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/verify_fast.py), [check_k_ge_1.py](D:/Work/science/veneziano-critical-dimension/independent/review2425/check_k_ge_1.py)):*
    1. With **full** five-point pairing (both single-cell $Q_+$ and two-cell $Q_-$ loci) restricted to $K \ge 1$ (every $c_{ij} \le -1$), $r = 1/2$ is **already inconsistent at levels $\le 3$**:
       - With H4: 88 unknowns, $\operatorname{rank}(A) = 84 < \operatorname{rank}([A\mid b]) = 85$ (inconsistent). Same inconsistency at every tested $r \ne 0$: $r \in \{-3/4, -1/2, -1/4, 1/3, 1/2, 1, 2\}$; consistent at $r = 0$ ($\operatorname{rank} = 84$, dim 4).
       - Without H4 (5 independent charts): 635 unknowns, $\operatorname{rank}(A) = 623 < \operatorname{rank}([A\mid b]) = 624$ (inconsistent).
    2. Even restricting further to **single-constant ($Q_+$) loci only** with $K \ge 1$ (dropping all $Q_-$ equations, which is what `pairing.py` with `gap=1` actually computes), $r = 1/2$ is consistent at levels $\le 3$ (dim 5 with H4; dim 17 without H4) **only because the check stopped at level 3**—at **levels $\le 4$** it is **inconsistent**:
       - With H4: 223 unknowns, $\operatorname{rank}(A) = 218 < \operatorname{rank}([A\mid b]) = 219$ (inconsistent), whereas $r = 0$ is consistent ($\operatorname{rank} = 218$, dim 5).
       - Without H4 (using `pairing.py`'s own `solve(4, Fraction(1, 2), 1)`): returns `None` (inconsistent), whereas `solve(4, Fraction(0), 1)` returns `17` (consistent).
  - *Repair:* Delete bullet 3 (or replace it with the true observation: dropping $K = 0$ allows solutions at level 2 for $r \ne 0$, but full $K \ge 1$ pairing already excludes $r = 1/2$ (and all tested $r \ne 0$) at level 3, and even single-constant $K \ge 1$ pairing excludes $r = 1/2$ at level 4—so excluding tachyons *is* enough at $m^2 = 0$, just at higher level!).

- **Problem 2 — WRONG (severity: repairable / factual error in satellite example):**
  - *Sentence concerned* (lines 553–554): *"The satellite term $B(Y_{13}+1, Y_{24}+1)$ shows the mechanism: it breaks pairing only at levels $(1,0)$ and $(0,1)$, and its crossed integral has exactly the forbidden pole at $K = 1$, a tachyon at $m^2 = 0$."*
  - *Why it fails & concrete calculation:* For $\Phi(u) = u(1-u)$, the pairing claim (breaks pairing only at $(1,0)$ and $(0,1)$) is **true**, because for $a, d \ge 1$, $r_0(a,d) = r_1(a,d) = \binom{a+d-2}{a-1}$. However, its crossed integral is
    $$B_-^{\text{sat}}(c-Y_{24}, Y_{24}) = -\frac{\Gamma(c - Y_{24} + 1)\,\Gamma(-1 - c)}{\Gamma(-Y_{24})},$$
    which has poles in $c$ at **both $c = -1$ ($K = 1$, residue $+1$) and $c = 0$ ($K = 0$, residue $+Y_{24} \not\equiv 0$)** (in addition to $c \ge 1$). Correspondingly, $B_{\text{sat}}(Y_{13}, -Y_{13}) = \frac{\pi Y_{13}}{\sin(\pi Y_{13})} \not\equiv 0$ does not vanish on $c = 0$. Pairing happens to hold at $(a,d) = (0,0)$ only because the $K = 0$ residue $+Y_{24}$ vanishes at $Y_{24} = 0$.
  - *Repair:* Say that $B_-^{\text{sat}}$ has poles at $K = 1$ (residue $1$, breaking pairing at $(1,0)$ and $(0,1)$) and $K = 0$ (residue $Y_{24}$, which vanishes at the sole $K=0$ collision $(0,0)$, leaving pairing intact there).

- **Problem 3 — MISLEADING / SELF-CONTRADICTORY for $m^2 \notin \{-1, 0\}$ (severity: repairable):**
  - *Sentences concerned* (lines 550–552): *"For $-1 \le m^2 < 0$ every such state would be lighter than $\phi$, the lightest state there is. For $0 < m^2 \le 1/3$ none of these values is in the spectrum $m^2 + n$ either. So the condition reads: exchanging neighbours costs only a phase, and the crossed orders have no states beyond the known spectrum. At $m^2 = 0$ the case $K = 0$ is an extra input: $\phi$ itself must not appear in the crossed channel."*
  - *What is right:* $-(p_1+p_3)^2 = 2m^2 - K$ at $c = -K$ is exact; $2m^2 - K < m^2$ for $-1 \le m^2 < 0, K \ge 0$ is exact; $2m^2 - K \ne m^2 + n$ for $0 < m^2 \le 1/3$ (in fact any $m^2 \notin \mathbb{Z}_{\ge 0}$) is exact.
  - *Why the physical gloss fails:* For the shifted Veneziano amplitude $B = \Gamma(Y_{13})\Gamma(Y_{24})/\Gamma(c)$ itself, 25(b) uniquely determines $B_- = -B\sin(\pi Y_{24})/\sin(\pi c) = -\Gamma(Y_{13})\Gamma(1-c)/\Gamma(1-Y_{24})$, whose $c$-poles lie at $c = 1, 2, 3, \dots$, i.e. at $\text{mass}^2 = 2m^2 + 1, 2m^2 + 2, \dots$.
    - At **$m^2 = -1$** (bosonic tachyon), $2m^2 + k = k - 2 = m^2 + (k-1)$ matches the spectrum $m^2 + n$, and $B_- = A(2134)$ genuinely is the crossed amplitude.
    - At **$m^2 = 0$**, $2m^2 + k = k$ matches $n \ge 1$, and $B_- = Z(1234\mid 2134)$ is the *mixed-ordering* Z-theory amplitude (lacking the $n = 0$ pole), whereas the single-ordering amplitude $A(2134) = \Gamma(Y_{13})\Gamma(-c)/\Gamma(-Y_{24})$ has a $\phi$ pole at $c = 0$ and does *not* satisfy 25(b)'s monodromy.
    - At **any $m^2 \in (-1, 0) \cup (0, 1/3]$** (any $m^2 \notin \mathbb{Z}$), the poles of $B_-$ at $2m^2 + 1, 2m^2 + 2, \dots$ are **not** in the spectrum $m^2 + n$ at all! So *"the crossed orders have no states beyond the known spectrum"* fails even for the shifted Veneziano amplitude when $m^2 \notin \mathbb{Z}$.
  - *Repair:* Distinguish $m^2 = -1$ (where $B_- = A(2134)$ has the exact same spectrum $m^2+n$), $m^2 = 0$ (where $B_- = Z(1234\mid 2134)$ is the mixed-ordering amplitude without the $\phi$ pole), and $m^2 \notin \{-1,0\}$ (where the monodromy partner $B_-$ of the shifted Veneziano integral has shifted crossed poles at $2m^2 + k$, not $m^2 + n$, so the no-extra-state reading applies strictly at $m^2 = -1$ and, with mixed ordering, at $m^2 = 0$).

- **What is right in *Limits* bullet 1 & 2:**
  - *"At $h = 0$, (b) gives the zero of Proposition 23, so $r = 0$ follows already at four points"* is **CORRECT**: $K = 0$ gives $A_4(Y, -Y) = 0 \implies H_r = \psi(1+r)+\gamma = 0 \implies r = 0$ (also checked numerically at $r = 1/2$: $A_4(0.37, -K-0.37) \ne 0$ for $K = 0, 1, 2$).
  - *"In Eq. (18) of arXiv:2302.12263 $\Phi$ also depends on $Y_{24}$"* is **CORRECT**: $\Phi(x; Y_{24}) = r\int_0^1 dy\,y^{r-1}(1-xy)^{-Y_{24}} = {}_2F_1(Y_{24}, r; 1+r; x)$ depends on $Y_{24}$ and is non-polynomial for $r \ne 0$.

---

## 5. Fairness of Novelty Statements

- **Theorem 24 (*What this means*, lines 528–531; *Relation to prior work*, line 873): FAIR.**
  The text explicitly credits `2610.01101` (saying (b) *"is a short consequence of arXiv:2610.01101"* via Eq. (13)) and accurately identifies the three genuine additions: (i) deriving the five-point crossing-spin degree bound from H1–H4 and positivity (`2610.01101` assumes it as an axiom and remarks it is not implied by $J \le m_e$ in general), (ii) finite level truncation to levels $\le 2$ (whereas `2610.01101` App. III Eq. (S19) uses infinitely many $d$), and (iii) showing via Theorem 14 that pairing cannot be replaced by factorisation, positivity, joint boundedness, and weak Regge behaviour.
- **Theorem 25 (*Prior work*, lines 562–563): MOSTLY FAIR, WITH CAVEAT.**
  The summaries of `2610.01101` App. VI and `2610.31197` (`rect.txt`) are accurate, and connecting `2610.31197`'s monodromy/nonspectral-channel vanishing mechanism to `2610.01101`'s residue pairing (and formulating it abstractly for a general triple $(B, B_-, B_+)$) is a fair, genuine observation. The caveat is that `2610.31197` already proves the exact $1 \times 1$ nonspectral vanishing mechanism from disk monodromy for arbitrary massive external states (Eqs. (3), (7)–(15)), and Theorem 25's physical interpretation as a general spectral condition only matches a physical crossed-channel spectrum at $m^2 = -1$ (and via mixed-ordering Z-theory at $m^2 = 0$), not at general $m^2$.

---

## 6. Audit of `multiparticle/pairing.py` (Step 4)

Read [pairing.py](D:/Work/science/veneziano-critical-dimension/multiparticle/pairing.py) only after completing Steps 1–3, and ran it directly (exit code 0, prints `pass`).

**What it tests accurately:**
- Exact `Fraction` arithmetic check of 4-point pairing ($0 \le a \le k \le 8$) and 5-point pairing (all 5 triangulations, no cyclic/reflection symmetry assumed, both $Q_+$ and $Q_-$ loci when `gap=None`, exact grid evaluation of degree $\le h \le L$) at $r \in \{0, 1/3, 1/2, 1, -1/4\}$ for levels $\le 1$ and $\le 2$. Prints `0` free parameters at levels $\le 1$ for all five $r$, `0` at levels $\le 2$ for $r = 0$, and `None` for the other four values.

**Where `pairing.py` does NOT test what the text claims:**
1. **`gap=1` silently drops all $Q_-$ (two-cell) equations** (line 38: `if gap is None:`), so `solve(L, half, 1)` tests only single-constant ($Q_+$) $K \ge 1$ loci, not full $K \ge 1$ pairing (which already returns `None` at $L = 3$). Furthermore, it stops at $L = 3$, missing that its own `pairing.solve(4, Fraction(1, 2), 1)` returns `None` while `pairing.solve(4, Fraction(0), 1)` returns `17`. This directly caused the false bullet 3 in *Limits*.
2. **`contour_defects` only checks the rational residue sum on $\mathbb{P}^1$** (lines 74–76: $\operatorname{Res}_{u=0}\omega + \operatorname{Res}_{u=1}\omega = -\operatorname{Res}_{u=\infty}\omega$). It never forms or checks the crossed-range integral $B_-$ over $(-\infty, 0)$ or its poles in $c$ (which is why the satellite's $K = 0$ pole and the order-of-limits subtlety in Theorem 25(a) went undetected).
3. **Missing numerical test of Theorem 25(b):** Line 565 of `MULTIPARTICLE.md` says under `Checks (pairing.py)`: *"The relation in (b) was tested numerically on a satellite, at one point."* No such test exists in `pairing.py`.
4. **Minor assertion weakness:** Line 88 asserts `one is not None and (two is None) == (r != 0)` rather than `one == 0` and `(two == 0 if r == 0 else two is None)` (though stdout prints `0`), and only tests $s_0 = +1$ (harmless by homogeneity).

---

## 7. Verification Scope & Limitations

- **Checked by computer (exact rational / symbolic arithmetic + high-precision `mpmath`):**
  - Independent 5-point pairing linear system over $\mathbb{Q}(r)$ and rational $r \in \{0, 1/2, 1, -1/2, -3/4, 2\}$, for both $s_0 = \pm 1$, with H4 (27 unknowns) and without H4 (175 unknowns), at levels $\le 1$ and $\le 2$, both with and without $c_{ij} = 0$; exact left-nullspace obstruction numerator GCD $= r$.
  - Exact rational `DomainMatrix` rank checks over $\mathbb{Q}$ for $K \ge 1$ pairing at levels $\le 2, 3, 4$ across $r \in \{-3/4, -1/2, -1/4, 0, 1/3, 1/2, 1, 2\}$, both with/without H4 and with/without $Q_-$; plus direct execution of `pairing.py` and `pairing.solve(4, 1/2, 1)` / `pairing.solve(4, 0, 1)`.
  - Symbolic verification of Theorem 25(a) (both $-\operatorname{Res}_{u=\infty}\omega$ and $\operatorname{Res}_c B_-$ in both orders of limits!) for $0 \le a, d \le 3$ on $\Phi = 1$, satellite $\Phi = u(1-u)$, and 5-point $h = 1$ string residue $\Phi = 1 - Y_{35} + c_{24} u$.
  - Symbolic verification of Theorem 25(b)'s monodromy elimination $B = -(-1)^h B_-\sin(\pi c)/\sin(\pi Y_{24})$.
  - 30-digit `mpmath` evaluation of $A_4(0.37, -K-0.37)$ at $r = 1/2$ for $K = 0, 1, 2$.
- **Checked by hand / reading only:**
  - Kinematic derivation of the 5-point degree bounds from H1–H4 and spin-$j$ projectors; Theorem 24(a), (b) hand proof, (c), (d) crossing-spin bound for all $n$ and (S38) contradiction.
  - Line-by-line comparison of all 11 condition-table rows and novelty claims against `2610.01101.txt`, `2605.11084.txt`, `2612.00152.txt`, `2302.12263.txt`, `rect.txt`, and `GRH_NOTE.md`.
  - Analytic verification of the $m^2$-dependent pole spectrum of $B_-$ in *Reading* and of Theorem 6's complete monotonicity at $n = 4, 5$.
- **Not checked:**
  - Proof of Theorem 14 itself (taken as given per instructions, using only its stated construction).
  - Exact symbolic-$r$ obstruction polynomial for $K \ge 1$ at levels $\le 3$ (full pairing) or $\le 4$ (single-constant pairing): verified at eight rational values of $r$ for level $\le 3$ and at $r = 0, 1/2$ for level $\le 4$, not over symbolic $\mathbb{Q}(r)$ (though sufficient to refute *Limits* bullet 3, which is specifically stated for $r = 1/2$).
  - Whether Theorem 14's $A_n$ ($n \ge 5$) fails complete monotonicity (the table conservatively says *"not decided"*).
