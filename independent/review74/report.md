# Independent review of Theorem JJ (`SLIDE.md`) and `FLAT.md`

Targets: `tendim/SLIDE.md` (post-`attack82`) and `tendim/FLAT.md` (steps 3, 5, 8). Checks: `python -B -X utf8 check.py` (~20 s). Verdict formed before reading `independent/attack82/report.md`. **(computed)** = checked algebraically or in `check.py`; **(argued)** = reasoning without full proof.

## Verdict table

| Item | Verdict | Summary |
|---|---|---|
| 1a. `SLIDE.md` Part 1 ($\mathcal{M}=\mathbb{R}^k/\Gamma$) | **repairable** | Missing $Q$-anchor, orbifold regularity, $k=1$ reflection |
| 1b. `SLIDE.md` Part 2 (trees at $y$, images) | **repairable** | Background shift & fermion trees implicit; $T^k/\mathbb{Z}_2$ holds |
| 2. `SLIDE.md` Part 3 ($5\le d\le 9$, $K_0/V$) | **repairable** | **Bug at $d=9$** ($a\ne b$ absent); smearing & angles hold |
| 3. `SLIDE.md` Part 3 ($d=4$, M5) | **repairable** (cond.); **fatal** if derived | M5 ill-defined; regulated M5 suffices, **counterexample** refutes deriving M5 |
| 4. `SLIDE.md` Parts 4–5, $3/(8\pi^4)$ | **survives** | Exact constant & covering bound; two wording fixes |
| 5. `SLIDE.md` "Without string trees" | **survives** | Windowed scaling exact ($d=5..9$); theorem possible; new in $d=5..7$ |
| 6. `FLAT.md` Steps 3, 5, 8 | **survives** | All three rewritten proofs hold; minor polish in 3 & 5 |

## 1. Parts 1 and 2 of `SLIDE.md`

**Part 1 (argued).**
- *Failing line (`SLIDE.md:26`):* "A symmetry around a closed path must commute with all supercharges. On the 8 + 8 states of the multiplet only ±1 does." Without holding other sheets fixed, holonomy could rotate $Q\to\tilde{R}Q$. *Repair:* move sheet $i$ with sheet $j$ fixed, anchoring all 16 supercharges on $j$; on sheet $i$'s real irreducible $\text{Cl}(8,0)$ multiplet, Schur's lemma leaves $\pm 1$.
- *Failing lines (`SLIDE.md:13,19`):* "complete space $\mathcal{M}$" allows branched flat covers (e.g., a $4\pi$ cone in $k=2$: complete, flat away from $0$, holonomy $+1$) and omits discreteness of $\Gamma$; for $k=1$ ($d=9$), $y\to\lambda-y$ has codimension-1 boundary fixed points, unreachable by smooth interior loops. *Repair:* require $\mathcal{M}$ to be a complete flat orbifold (nearby vacua separated by $W$ masses) and note $k=1$ reflection crosses the fixed point.

**Part 2 (computed & argued).**
- *Failing line (`SLIDE.md:27`):* "A constant commuting scalar is a constant gauge field... This gives the trees and masses at $y$." M1 supplies only *on-shell* bosonic trees at $y=0$, neither a 10D Lagrangian nor fermion trees. *Repair (argued):* all $n$-point $y=0$ trees fix the tree 1PI action up to field redefinitions, flat kinetic coordinates (M3 + 16 SUSY) fix $y$, and 16-SUSY Ward identities fix the superpartner tower $s$.
- *Reflection quotient (computed):* On $T^k/\mathbb{Z}_2$ ($V=V_{\text{torus}}/2$), bulk branes keep $g^2=4\pi g_s$, no Möbius strip contributes to $(1_i,2_i;3_j,4_j)$, and $\{y_i+\lambda,-y_i+\lambda\}$ has density $2/V_{\text{torus}}=1/V$, giving $P^2 c V/K_0\to 1$ (`check.py` #4: `0.999996`, `1.000001`, `1.000085` for $k=1,2,6$, $P=0.02$).
- *Circularity (argued):* M1–M3 + finite $V$ nearly specify D$(d-1)$-branes on $T^k$ or $T^k/\mathbb{Z}_2$ ($\kappa_d^2=\kappa_{10}^2/V$ known); M4 genuinely adds **no-cancellation** in $5\le d\le 9$.

## 2. Part 3 for $5\le d\le 9$

- *Failing line (`SLIDE.md:14`):* "Scalars 1, 2 on sheet $i$ scatter off scalars 3, 4 on sheet $j$ ... with internal directions $a\ne b$." At $d=9$, $k=1$, so **$a\ne b$ does not exist**. *Repair:* for $d=9$ (or all $5\le d\le 9$, since $d-3\ge 2$), scatter gluons with $\varepsilon_1=\varepsilon_2\perp\varepsilon_3=\varepsilon_4\perp\text{momenta}$ and average with $P^{d-5}(1-P/\lambda_0)^7(1+7P/\lambda_0)$ in $d-4\le 5$ transverse dimensions.
- *Angle dependence (computed & argued):* In the $N=0$ 10D SYM $W$-cut (`check.py` #2), bosons (`184.49`–`187.65`) and fermions (`62.92`–`59.75`) vary with $\hat{n}\cdot\hat{e}_{a,b}$, while their sum is `247.4023` $=4t_8^2$ at all angles. At all string levels, $\partial_n X^a=\ell^a/\pi+\dots$ brings 0 fermions ($\le 6<8$ zero modes), so Riemann's identity kills all angle terms in the full multiplet (superpartners are essential).
- *Averaging & limits (computed & argued):* In $d-2\le 7$ transverse dimensions, Wendland's $P^{d-3}(1-P/\lambda_0)^7(1+7P/\lambda_0)$ times the full subtraction kernel stays strictly positive across $d=5..9$, $\lambda_0\in[10^{-4},5]$, $t'/\lambda_0^2\in[1.0001,10^5]$, $q=2\ell\lambda_0/\sqrt{t'}\in[0,30]$, for fixed $z_{1,2}<0$ and $z=-\eta P^4$ (`check.py` #1: min scaled weight $+7.6\times10^{-3}$ to $+1.6\times10^{-4}$). *Omission (`SLIDE.md:28-29`):* specify fixed $z_{1,2}<0$, note the gap $M_{\text{gap}}>0$ removes $t'<\lambda_0^2$ ($\lambda_0<M_{\text{gap}}$), and note errors $O(|z|/m^4,P^2/m^2,\alpha'P^2)$ vanish uniformly for $\ell>L_0$ while $\ell\le L_0$ gives $o(1/P^2)$.

## 3. Part 3 for $d=4$ and M5

**Well-definedness (computed & argued).** *Failing lines (`SLIDE.md:15,30`):* "In impact parameter $b$, the contribution of the other states to the $t^2$ coefficient does not increase with $b$ at large $b$. The towers below satisfy this." The raw 2D Fourier transform is **undefined**: M4 controls only *small* $P^2>0$ ($P^2\le t'$), and even for the towers $\sum_{\vec{\ell}}K_0/(2\pi^4(b^2+\ell^2)^3)=\infty$. *Repair:* state M5 on $\Delta_\Lambda\tilde{c}_{\text{other}}(b)=\int\frac{d^2P}{(2\pi)^2}(e^{i\vec{P}\cdot\vec{b}}-e^{i\vec{P}\cdot\vec{b}_0})\chi(P/\Lambda)c_{\text{other}}(P)$ (smooth radial $\chi$ on $P<\Lambda$, $\chi(0)=1$) or $\partial_b\tilde{c}_{\text{other}}\le 0$ at large $b$ (even $o(\ln b)$ suffices).

**Sufficiency (computed).** Regulated M5 + I3 **suffices**: for $c_{\text{total}}=\kappa_4^2/P^2+r(P)$, $r=o(1/P^2)$, splitting at $P=1/b$ bounds $r$ by $o(\ln b)$, so $\Delta_\Lambda\tilde{c}_{\text{total}}=-\frac{\kappa_4^2}{2\pi}\ln b+o(\ln b)$. With $\Delta_\Lambda\tilde{c}_{\text{images}}=-\frac{K_0}{2\pi V}\ln b+O(1)$, M5 gives $\kappa_4^2\ge K_0/V$.

**Counterexample (computed).** At order $g^4$, M5 does **not** follow from unitarity, analyticity, $t\leftrightarrow u$ crossing, Froissart/locality, or $s$-channel unitarity and polynomial boundedness. Put $s(t')=c\ln(t'/M_0^2)$ ($t'\ge M_0^2>0$), $w(s)=\sum_{n\ge0}(1-e^{-2^{-n}sM_s^2})/s>0$, and build $\text{Im}\,A_{\text{other}}(P^2,t')$ from the exact $S^2$ heat-kernel difference $K_{S^2}(\frac{1}{2st'},\cos\theta)-K_{S^2}(\frac{1}{st'},\cos\theta)$ (`check.py` #3):
- Every $SO(3)$ partial wave $\rho_\ell\propto w(s)[e^{-\ell(\ell+1)/(2st')}-e^{-\ell(\ell+1)/(st')}]$ is **strictly positive** ($\ell\ge 1,t'\ge M_0^2$; gap $M_0$, entire in $P^2$, Martin–Lehmann analytic).
- Impact parameters follow Regge diffusion $b\sim\sqrt{\ln t'}$ (stronger than Froissart $b\lesssim\ln t'$); at fixed $P^2>0$, $\text{Im}\,A_{\text{other}}\sim t'^{2-cP^2}\ln\ln t'=o(t'^2)$ (I2); higher $z^n$ terms are finite at $P^2=0$.
- Since $s[\frac{1}{2}w(s/2)-w(s)]=e^{-sM_s^2}-1$, the dispersion integral yields $c_{\text{other}}=-\frac{\kappa_0^2}{P^2}+\frac{\kappa_0^2}{P^2+M_s^2}+(\text{finite } S^2\text{ remainder})$ (`check.py` #3: $P^2 c_{\text{other}}\to -1$, remainder $\sim -0.05$). Setting $\kappa_0^2=K_0/V$ kills the graviton ($\kappa_4^2=0$), leaving a unitary massive spin-2 pole at $M_s$ and an *exponentially local* total amplitude $\tilde{c}_{\text{total}}(b)\propto K_0(M_s b)$.
- *Why:* Order-$g^4$ unitarity enforces $\rho_\ell\ge0$ without $a_\ell\le1$; here $a_\ell\sim t'/\ln t'$ (softer than the towers' $t'^2$), giving $\tilde{c}_{\text{other}}(b)=\frac{\kappa_0^2}{2\pi}[\ln(M_sb/2)+\gamma_E+K_0(M_sb)]\sim+\frac{\kappa_0^2}{2\pi}\ln b$. Non-perturbative $a_\ell\le1$ (gap $M_0$) bounds $\tilde{c}\le8/(\pi M_0^2)$, but breaks down with the towers at $t'\sim M_{\text{Pl}}^2$. Thus M5 is not locality—it nearly assumes no pole cancellation.

## 4. Parts 4–5 and "Without string trees"

**Parts 4–5 (computed).** $K_0(d=4)/(v_6(2\pi\alpha')^6)=3/(8\pi^4\alpha'^2)$ (`check.py` #4). The Dirichlet domain $\mathcal{F}\subseteq B(\tilde{y}_0,\text{diam}\,\mathcal{M})$ proves $V\le v_k(2\pi\alpha'm_{\max})^k$ (sharp at $k=1$). Part 5 holds since infinite-covolume $\Lambda$ has rank $r\le k-1$, giving $P^2c\to0$. *Polish (`SLIDE.md:22`):* specify "lightest stretched $W$" (a lighter unrelated state breaks the bound) and repeat "under M5" for $d=4$.

**Without string trees (computed & argued).** Integrating the $W$-cut over $[4m^2,4Cm^2]$ gives $\gamma_d(C)g^4m^{d-8}$ with finite $\gamma_d(C)>0$ in **all** $d=4..9$, even $d=8,9$ where the full box diverges (`check.py` #5). Summing $\sim m^{9-d}dm/V'$ images up to $\Lambda$ yields $\propto g^4\Lambda^2/V'$. *Theorem?* **Yes for $5\le d\le 9$:** fix $\lambda_0>0$ and smear with $P^{d-3}(1-P/\lambda_0)^7(1+7P/\lambda_0)$ ($\langle c\rangle<\infty$); images $m\in[m_0,\Lambda]$ prove $\Lambda^2\lesssim(V'/g^4)\langle c\rangle/\langle 1\rangle$. *Beyond non-renormalisability?* No in $d=8,9$ (one $W$ fails I2). **Yes in $d=5..7$ (and $d=4$):** maximal SYM is 1-loop UV-finite at 4 points (all-loop finite in $d=4$), yet the compact lattice yields 10D SYM's 1-loop quadratic UV divergence, upgraded by positivity into an un-cancellable no-go.

## 5. `FLAT.md` Steps 3, 5, and 8

All three rewritten steps **survive**:
- **Step 3 (computed):** For $d_\perp=2,3,4$, the $n^3$ parts of $[R_m(\varepsilon),R_n(T')]$ and $[R_m(1),R_n(T')]$ have zero $J,L$ terms and equal $s_M(Z)+\frac{1}{2}D_M(Z)$ and $D_M(T')-2s_M(T')$ (err `1.1e-14`, `check.py` #6), matching at $M=0$ ($s_0=0$). *Polish (`FLAT.md:25`):* for $n=2$, $\{T',T''\}$ gives only the trace, so $[s,s]=\text{poly}$ gives $S=0$ and trace/antisymmetric contact terms; $D=0$ on traceless $T'$ follows from $R_n(T')=0$ in $[R_m(1),R_n(T')]=0$.
- **Step 5 (computed algebraically):** Jacobi with $L$ fixes weights $0$ ($U$), $1$ ($C$); for $w\perp v$, $[J_p^{vw},X_m^{av}]=X_{p+m}^{aw}$ kills $[U_M^{ab},X_l^{cw}]$. Varying $v$ ($n\ge2$) makes $U_M$ central, normal, and energy-lowering ($M>0$), so $U_M=0$ ($M\ne0$). *Polish (`FLAT.md:27`):* $U_0^{ab}$ is central commuting hermitian, hence a scalar $u^{ab}$ per eigenspace.
- **Step 8 (computed):** Bullet 1 gets $(m/\alpha')\Sigma_{uw}A_m^I$ from $[p_j\Sigma^{uj},mx^wA_m^I]$ and kills $\Sigma$ via $A_{-m}^I$; Bullet 2's $T_m=L_m-imJ_m^{uw}$, $[\Lambda'(p),T_m]=0$, $[T_m,X_l^{a\bar{p}}]=(m-l)X_{m+l}^{a\bar{p}}$ (`check.py` #6: err `0.00`), and Jacobi with $T_k$ ($m+l+k=0$) yield $0=(4k/\kappa)Z\implies Z=0$; Bullet 3's $\frac{1}{m}A_{-m}^I R_m(I\otimes u)$ covers $I=u$ and $I\ne u$; Bullet 4 kills normal nilpotent $\Lambda'_u+i\Lambda'_w$.

## 6. Comparison with `attack82`, novelty, and ratings

**Comparison.** Agrees with `independent/attack82/report.md` on reflections, superpartner doubling to $K_0/V$, $3/(8\pi^4)$, and field-theory W bosons, but diverges twice: (i) refutes `attack82` §7.1's hope of deriving M5 from unitarity and locality at order $g^4$ via an explicit counterexample, and flags M5 as ill-defined; (ii) catches the $d=9$ ($k=1$) $a\ne b$ bug in M4, Part 1's missing $Q$-anchor and orbifold regularity, and the $d=5..7$ vs $d=8,9$ split in "Without string trees".

**Novelty.** Generic arXiv searches found no lower bound on $\kappa_d^2$ from open-string trees + compact moduli space + positivity. Cite alongside Taylor (`hep-th/9611042`), Vafa (`hep-th/0509212`), `2110.10157`: Häring–Zhiboedov (`2410.21499`), Caron-Huot et al. (`2102.08951`), and 4D gravitational positivity (`2007.15009`, `2610.19149`).

**Ratings** (10 = Nobel, 8–9 field-defining, 6–7 strong top-venue, 4–5 solid, 1–3 incremental):
- **Theorem JJ:** **3.5** (M1–M3 + finite $V$ nearly specify D-branes on $T^k$ or $T^k/\mathbb{Z}_2$; no-cancellation holds in $5\le d\le 9$, while $d=4$ stays blocked by the M5 counterexample).
- **Whole chain:** **5.0–5.5** (cohesive and audited, but all endpoints are known flat/toroidal string theories under strong inputs).
- **To raise:** Proving "Without string trees" as an explicit cutoff theorem raises JJ to **4.5–5**; removing M5 in $d=4$ via non-perturbative ($a_\ell\le1$) unitarity, relaxing to $\le8$ supercharges (curved moduli spaces), or deriving exchange relations from four-point axioms would raise the chain to **6–7**.
