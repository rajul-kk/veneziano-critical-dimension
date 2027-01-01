# Referee Report: `tendim/RANK.md` (Theorems PP, QQ, RR, SS)

Check: `python -B -X utf8 check.py` (~7s). **(C)** computed, **(A)** argued, **(Q)** quoted. `GAUSS.md` equations/constants check out (C); minor: typo `delta_{e)(a}F_{bcd)(f}` (line 32) and suppressed dilaton scaling of $c$ (A).

## Verdicts

| Item | Verdict |
|---|---|
| PP part 1 | **Repairable** (torus PDE holds; proof gaps fixed below) (C, A) |
| PP part 2 | **Survives** ($n_{ij}$ density symmetry claim false for $|Q_i|\neq|Q_j|$) (C) |
| PP part 3 | **Repairable** (supp $\le 2$) / **Wrong** (general $Q$: $n-k$ unbounded) (C, A) |
| RR | **Repairable** (**Wrong** as written: elliptic fixed points, permutations) (C, A) |
| SS | **Survives** (write $i\in\Lambda^\perp/\Lambda$) (C, A) |
| SS consequence | **Wrong** (unjustified: EFT/G4 fail at cusp + spectrum gap) (A) |
| QQ | **Survives** (near-tautology; exact for all $\delta>0$; exclude all poles) (C, A) |

## 1. PP Part 1 (Torus Equations)
Exact Narain Maurer-Cartan derivatives on $\mathrm{SO}(n,k)/(\mathrm{SO}(n)\times\mathrm{SO}(k))$ confirm $\Delta_i F=\kappa^2\partial_i^2(x^2F)-\text{charges}$ at $O(V_{\mathcal{M}}^{-1})$ (C). Repairs: (i) `rank.py` drops $12F_{iimm}$ in $e=f=m$ before proving $F_{iimm}=0$; actually $\nabla_i^2$ on `mmmm`/`mmnn` decouples identically, giving $(6+k(q-1))\bar F_{mmmm,mmnn}=0$, then $(22+k(q-1))\bar F_{iimm}=0$ for $F\sim V_{\mathcal{M}}^{-q}$ (C), with no point charges since $Z_{L,m}=Z_{R,m}=0$ at massless $w=0$ loci and fixed-$Q^2$ $w\neq 0$ states stay massive as $R\to\infty$ (A). (ii) Omitted cross term $2\sum_\alpha X_{i\alpha}R_{i\alpha}F$ integrates to zero on the nilmanifold and is $O(1/R^2)$ locally, verified on the heterotic tail (C). (iii) $F\sim e^{p\sum\rho}$ omits shape moduli and the $k=3$ double root ($p=-1$, log mode); averaged $\nabla_i^2$ alone gives volume ODEs with no shape derivatives and homogeneous modes $V_{\mathcal{M}}^{c/k-1}$ ($c\in\{2,6,12,22,30\}$), all subleading to $V_{\mathcal{M}}^{-1}$ for $1\le k\le 6$, killing the $k=3$ log mode (C, A). Define $\rho_m=\log R_{\mathcal{M}}=-\log R_{\text{het}}$.

## 2. PP Parts 2–3 and $x^2 F(x)=\sum w_Q(Q\cdot x)^6$
Weights $|Q_i|^{2-k}|Q_i|^k=Q_i^2$ and triple rank ($r\ge 5$) hold (C). Density $n_{ij}\propto\sum Q_i^4Q_j^2$ is **not** symmetric when $|Q_i|\neq|Q_j|$ ($Q=(2,1)\Rightarrow 16\neq 4$) (C). **Support-$\le 2$ repair:** summing $15n_{ij}=N_i$ over $i\neq j$ with $a^4b^2+a^2b^4\le a^6+b^6$ proves $r\le 16$ for all real 2-sheet charges and $w_Q\ge 0$ (A, C); $r=16-s_i/n$ requires $|Q_i|=|Q_j|$.

For **arbitrary spanning $Q,w_Q\ge 0$**, $n-k\le 16$ is **wrong** ($m=n-k$ unbounded) (C, A): triples $\{Q\in\{0,\pm 1\}^m:\|Q\|_0=3\}$ plus $w_0=60(m-4)-2(m-1)(m-2)>0$ singletons solve $17\le m\le 28$ with $F>0$ ($m=17,w_0=300$); single-orbit equal-weight ($w_Q=1$) integer solutions occur at $m=92,p=8$ and $m=496,p=40$; i.i.d. $Q\in\{0,\pm 1,\pm 2\}^m$ with weights $(6/15,7/30,2/30)$ solve all $m\ge 17$, as do Leech $\Lambda_{24}$ minimal vectors ($m=24,w_Q=1$) and spherical 6-designs (C, A). Also $\partial_i^2P=0$ misses square-free sextics (even $\{\pm 1\}^6$) (C). For reductive Lie roots $m\le 16$ holds: $\ge 3$ factors fail ($a^3+b^3+c^3\nmid a+b+c$); non-simply-laced $B_2=C_2$ passes equally weighted, while $B_m,C_m$ ($m\le 15$), $F_4$ ($w_S/w_L=8$), $G_2$ ($w_S/w_L=27$) pass with unequal weights (C, A).

## 3. Theorem RR
Steps 1 (Kronecker/Minkowski) and 3 ($\mathfrak{n}_{\max}$ injectivity; $\mathrm{O}(k)\times\mathrm{O}(k)$ at $n=k$, no $i$ for $n\le k$) survive; $\mathrm{tr}(X^2)=0\Rightarrow\|X_K\|_F=\|X_P\|_F$ closes Step 2's closeness to 1 (C, A). **Literal "closed and small" is wrong** (C): (a) near a fixed point of $\Gamma\cap K$ (three $180^\circ$ rotations in $\mathrm{SO}_0^+(1,3)$ preserving $\mathbb{Z}^4$, $n=1<k=3$), three $O(\varepsilon)$ translations return to $O(\varepsilon^3)$ yet $\gamma_a^2=I\Rightarrow\log(\gamma_a^{M_N})=0$; (b) permutation $\gamma=\exp(\varepsilon N_i)k_{i\leftrightarrow j}$ returns $i\otimes R_1$ yet $\log(\gamma^2)/\varepsilon=(i+j)\wedge(L_1+R_1)$. **Repair:** require monodromies to fix $i$ and the $\mathbb{R}^k$ frame (or require the torsion-free subgroup of $\pi_1(\mathcal{M})\subset\Gamma$ to span $i\otimes\mathbb{R}^k$).

## 4. Theorem SS and $n\le 26-d$
Meyer ($n\ge k+3$ sharp: $x_1^2+x_2^2+x_3^2-7x_4^2=0$ fails mod 8), Witt splitting, Eichler shifts (also non-unimodular), finite index, and $O(\varepsilon)$ shifts along $i\otimes v_{a,R}$ ($O(\varepsilon^2)$ error) hold (C, A); write $i\in\Lambda^\perp/\Lambda$ (null $i\in\Lambda$ gives $O(\varepsilon^2)$ B-shifts) (C). Bonus: $\bar F\not\equiv 0$ forbids any uncharged $U(1)$ in $W$ (C, A).

**Consequence $n\le 26-d$ is unjustified** (A): as $\varepsilon\to 0$, $k$ KK towers descend at $m_{\text{KK}}\sim\varepsilon M_{\text{Pl}}\sim D$ and $g_{10}^2=g_d^2/\varepsilon^k\to\infty$ (strong 10d coupling; $d=4$ axio-dilaton/instantons), breaking particle EFT so G4/Ward must be assumed non-perturbatively; finite-index $\Gamma$ and completeness are global duality inputs; $\bar F\equiv 0$ must be excluded; without support $\le 2$ or Lie roots, Section 2 gives unbounded $n-k$.

## 5. Theorem QQ
Correct for $5\le d\le 9$ (exact for all $\delta>0$ since $c_4>0\Rightarrow A_\lambda(r)\ge 1+\frac{\lambda}{2k}\kappa^2r^2$) (C), excluding all singularities (stuck branes/fixed objects); fails at $d=4$. A two-line Taylor restatement of $\Delta a=\kappa^2\lambda a$ bounding a constant-$a$ ball, not compactness (A).

## 6. 16-Supercharge Vacua
$SO(32)$ on $T^k$ and $O^+/\widetilde{O}^\pm$ orientifolds ($r\ge 5$) satisfy PP part 3 and tadpoles (missing $r\le 4$ and swampland counts like 7d $r=12,n=15$) (C, A). $E_8\times E_8$, CHL ($E_8,F_4\times F_4$), F-theory K3 junctions, and 7d $\mathbb{Z}_n$ triples violate support $\le 2$ ($\mathbb{Z}_{4,5,6}$ also have $n<k+3$) (A). Notably, 7d $\mathbb{Z}_2$ ($E_8\supset F_4\times G_2$, $F_4\times F_4$) yields $w_S/w_L=1+7=8$ and $\mathbb{Z}_3$ ($E_8\supset G_2\times F_4$, $G_2\times G_2$) yields $w_S/w_L=1+26=27$, hitting the exact $x^2\bar F=\sum w_Q(Q\cdot x)^6$ ratios (C, A). M5-branes on $T^5/\mathbb{Z}_2$ give chiral 6d $(2,0)$ with $n_T=21>20$ ($k=5$, tensionless strings, outside G1/G3); on $S^1$ to 5d ($n=21$) they match D4/heterotic; decoupled M5s on $T^2$ evade via $\kappa=0$ (A, Q).

## 7. Novelty (Opened arXiv Abstracts)
Other $r\le 26-d$ proofs use cobordism/anomalies (`2008.11729`), 8d 3-branes (`2104.05724`), instanton-moduli compactness (`2110.10157`), and 9d black-hole entropy (`2303.13585`) (Q); none use the $F^4$ PDE. Lower-dimensional $F^4$/duality/10d-anomaly links are standard (`hep-th/9611205`, `hep-th/9707126`, `hep-th/9709058`, `hep-th/9811228`, `hep-th/9901020`, `hep-th/0001083`, `hep-th/0205073`, `1508.07305`, `1608.01660`, `1702.01926`) (Q), but deriving $r=16-s_i/n$ from the $d$-dim $F^4$ PDE appears new. Parabolic cusps/KK towers are standard (`1910.01135`, `2210.13471`, `2412.03640`, `2508.18401`) (Q); RR's small-torus-to-partners proof was not found verbatim.

## Ratings
(10 Nobel; 8–9 field-defining; 6–7 strong top-venue; 4–5 solid; 1–3 incremental.)
**PP:** 5 | **QQ:** 2 | **RR:** 5 | **SS:** 4 | **Whole chain (with `GAUSS.md`):** 5.
*To raise to 6–7:* prove cusp charges form a reductive Lie root system (excluding $m\ge 17$); justify Ward/G4 non-perturbatively at the cusp (including $d=4$ $\mathrm{SL}(2,\mathbb{Z})$); derive weak mixing or finite-index $\Gamma$ bottom-up.
