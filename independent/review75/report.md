# Referee report on `tendim/REGGE.md`

Independent audit of `tendim/REGGE.md` and `tendim/regge.py` (background: `SLIDE.md`, `FORCE.md`, `STRETCH.md`). Verdict formed before reading `independent/attack83` and `independent/attack84`; compared in §8. **Computed** = `check.py` (<10 s, `python -B -X utf8 check.py`) or exact algebra. **Argued** = analytic proof/reasoning without numerical check.

## Verdict table

| Item | Verdict | Summary |
|---|---|---|
| Comparison lemma (`REGGE.md:15-17`, `regge.py:10-16`) | **Repairable** | True for $\lambda < 2m_{\min}$; omits $\lambda$ bound, imprecise Fubini line, narrow script |
| Theorem LL, Part A (`REGGE.md:37-43`) | **Survives** | Steps 1–6 valid; minor justifications needed (Abel's theorem, $P\to 0^+$) |
| Theorem LL, Part B (`REGGE.md:45-51`) | **Repairable** | $q\le 2$ holds; Step 2 fails as written (alternating kernel derivatives), repaired via Martin induction |
| E1 derivability / string example (`REGGE.md:26,55-59`) | **Fatal** (deriving E1) / **Survives** (string) | Underivable from two-channel positivity + factorisation (counterexample); holds for separated D3-branes iff $M<q_{\min}$ |
| Sharpness $F=(k/2)/((x+P^2)^2+P^2)$ (`REGGE.md:53`) | **Survives** | Proved for all exact Legendre waves and $u\ge 3.42$ patch; $\tfrac{1}{2}$ formally sharp |
| Proposition 1 (`REGGE.md:63-70`) | **Survives** | All 3 counterexamples hold; Ex. 3 omits $n\ge 0$ |
| Theorem KK (`REGGE.md:74-79`) | **Repairable** | Multi-trajectory statement omits $\alpha_i'(0)\neq 0$; counterexample breaks stated R2 |

## 1. Comparison lemma (separated sheets, full kernel)

**Argued.** Separated sheets have mass gap $t_{\text{th}}=4m_{\min}^2>0$, keeping $t$- and $u$-cuts disjoint for $P^2<2t_{\text{th}}$, and elastic $t$-channel scattering gives $\rho_l(t')\ge 0$. Weight $(1-p)_+^7(1+7p)$ is Wendland's $\psi_{6,1}$ (positive definite in $\mathbb{R}^9\supset\mathbb{R}^3$, hence positive on every $S^2$ Legendre wave without kernel). With full kernel $K(t',P^2)=(2t'-P^2)/((z'-z_1)(z'-z_2))$, $z'=(t'-P^2/2)^2$, $K$ is smooth and even in $p=P/\lambda$, so $+112K_0 p^3\mapsto +c l^{-5}$ dominates the $O(p^5)\mapsto O(l^{-7})$ kernel shift and $p=1$ endpoint $O(l^{-8.5})$. For $F_T$ (`:11`), $T^6$ Poisson resummation gives $k/(P^2+2x/\alpha')$ from $q_n=0$, while $q_n\neq 0$ KK modes decay as $(\alpha'T_0)^{-\alpha'q_n^2/2}$ for $\alpha'T_0>1$ (uniform $O(1)$).

**Computed.** Across $t'/\lambda^2\in[1,10^4]$, equal/unequal $z_1,z_2\in[0,10^6]$, $l=0\dots 2000$, and both $z'=(t'-P^2/2)^2$ and $t'(t'-P^2)$, every averaged wave is positive (`min_val=9.64e-16`, $\min(1+b)^5I_l=0.0321$).

**Failing lines & repairs:**
- `REGGE.md:15`: omits $\lambda<2m_{\min}$ (else $|\cos\theta|>1$ for $t'<\lambda^2$). *Repair:* state $0<\lambda<2m_{\min}$.
- `REGGE.md:17`: "$|F|\le CF(x,0)$" does not alone justify Fubini. *Repair:* bound the absolute integrand, $K(t',P^2)|\operatorname{Im}A|\le CK(t',0)\operatorname{Im}A(0,t')$.
- `regge.py:12,14`: uses $z=t'(t'-P^2)$ (singular at ratio $1,p=1,z_0=0$) instead of $(t'-P^2/2)^2$, $z_1=z_2$ only, and $l<80$ ($b\lambda<1.6$ at ratio $10^4$). *Repair:* test `(ratio-p*p/2)**2`, unequal $z_i$, and $l=O(\sqrt{\text{ratio}})$.

## 2. Theorem LL, Part A ($\kappa_4^2\ge k/q$)

**Argued.** Steps 1–6 (`:37-43`) survive. Clarifications: Step 2 (`:39`) needs Abel's theorem for Dirichlet integrals on the improper I2 integral to give $F(x,P)\to c(P)$ (as $\operatorname{Im}A$ oscillates); bounded total measures $\rho_x([0,M^2])$ give weak limit $\rho_0$, $|H_0|\le h$, and $P^2c\to\rho_0(\{0\})=\kappa^2$ by DCT. Step 3 (`:40`) bounds $F$ on $(P_0,\lambda)$ via Step 1 at $\lambda$. Step 4 (`:41`) uses $(1-p)^7(1+7p)\le 1$ and $F(x,P)\le\phi(x)+2h$ via $P'\to 0^+$ in $F-H$ (using $F(x,P')\to\phi(x)$ by E0 + DCT). Step 6 (`:43`) holds directly at $x=2$ (E0), and varying $z_3<0$ forces the I3 residue linear in $z$ (spin 2).

## 3. Theorem LL, Part B ($q\le 2$)

**Argued & computed.** Doubling succeeds and E0 (all $x>0$) is used correctly, but **Step 2 (`:47`) fails as written**.

**Failing lines & repairs:**
- **Step 2 (`:47`) — main gap:** *"By E2 and positivity the sum converges there for $x=x_1$."* In $s=-P^2$, $g(t',s)=K(t',-s)/K(t',0)$ has **alternating-sign Taylor coefficients** at $s=0$ (**computed** at $t'=2,a_1=0.3,a_2=1.7$: $1,-0.566,+0.197,-0.051,+0.010,-0.0013$), so $F(x_1,\sqrt{-s})$ lacks positive derivatives (naive Pringsheim fails), and term-by-term differentiation from $P^2>0$ is unproved.
  *Repair (argued):* Separated sheets ($t'\ge t_{\text{th}}>0$) fix the $t'$-domain $[t_{\text{th}},\infty)$ under $z'=(t'+s/2)^2$ and make $g(t',s)=\sum\gamma_k(t')s^k$ analytic in $|s|<R_0=t_{\text{th}}$ with uniform $|\gamma_k(t')|\le C_0R_0^{-k}$. Martin's (1966) induction using $|P_l^{(k)}(x)|\le P_l^{(k)}(1)$ on $[-1,1]$ (Fatou + DCT at $s\to 0^-$) proves $M_n:=\frac{1}{n!}\int_{t_{\text{th}}}^\infty dt'\sum_l A_l(t')(2/t')^n P_l^{(n)}(1)<\infty$ and $M_n\le|f_n|+C_0\sum_{k=1}^n R_0^{-k}M_{n-k}$, giving $\sum M_n m^{2n}\le 2\sum|f_n|m^{2n}<\infty$ for $0<m^2<\min(R_f,R_0/(1+2C_0))$. Laplace's integral on $[0,\pi/3]$ gives $P_l(\cosh\alpha)\ge\frac{1}{3}e^{l\alpha/2}$ (**computed** min ratio $2.40$); with $\alpha=2\operatorname{arsinh}(m/\sqrt{t'})\ge 2\ln(1+\sqrt{2})m/\sqrt{t'}$, $\phi_{>B}(x_1)\le Ce^{-c'mB}$ ($c'=\frac{1}{2}\ln(1+\sqrt{2})$).
- **Step 1 (`:46`):** *Repair:* $x$-uniform $K$ follows from continuity of $F(x,\lambda)$ on $(0,x_1]$ (E0 + DCT) and finite limit $c(\lambda)$ as $x\to 0^+$ (I2 + Abel).
- **Step 3 (`:48`):** Hölder gives $C^\theta\phi(y)^{1-\theta}e^{-c'mB\theta}$; *repair:* take small $y<x\le x_*$ with $\phi(y)\ge 1$.
- **Step 4 (`:49`):** $r=K(t',P^2)/K(t',0)=1+O(P^2/t')$ spoils coefficient `3` if only $P_l\ge\frac{1}{2}$ is used. *Repair:* for $bP\le\frac{1}{2}$, $P_l\ge 1-\frac{1}{2}(bP)^2\ge\frac{7}{8}$; choosing $B\ge B_0$ (automatic for small $x_*$) so $r\in[\frac{3}{4},\frac{5}{4}]$ yields $\phi\le 2F(x,P)+3\phi_{>B}$ without $+C$.
- **Step 6 (`:51`):** *Repair:* require $\phi(x_0)\ge e^2$ (decreasing $t^{-1/2}\ln t$) and $\phi(x_k)\le\max(1,(t_0/t_{\text{th}})^{x_0})\phi(x_\infty)$ for $t_0>t_{\text{th}}$ so $\phi(x_\infty)=\infty$ contradicts E0.

## 4. E1: string example and impossibility of derivation

**String example (argued).** For separated D3-branes on $T^6$ at $O(g^4)$, $F_T(x,P)=k/(P^2+2x/\alpha')+\sum_{q_n\neq 0}k\cos(q_n\cdot y)/(P^2+q_n^2+2x/\alpha')+\dots$. Spin-0 massless states drop out at $x=0$ and sit at $\mu^2\ge 4/\alpha'$ for $x>0$. Thus **E1 holds iff $M<q_{\min}$** (lightest KK spin-2 mass); above $q_{\min}$, oscillating $\cos(q_n\cdot y)$ signs fail positivity.

**Underivable from two-channel positivity + factorisation (argued & computed):**
1. *Off-diagonal sheets:* $i\neq j$ gives $g_i g_j$, not squares; $i=i$ is IR-divergent in 4D.
2. *Spin-4 mixing in literal $F$ (**computed**):* Even for $i=j$ at $x=0$, a positive-norm spin-4 particle of mass $\mu$ contributes negative residue $g^2[70(z_1+z_2)/\mu^8-15/\mu^4]<0$ to $c(P)$ ($-36g^2$ at $\mu=1,z_i=-0.1,-0.2$).
3. *Spin-continuation obstructions for exact Froissart–Gribov $\tilde a_{2+x}(-P^2)$:* Carlson interpolation gives uniqueness, not positivity (Carlson-class functions $|f(J)|\le Ce^{-\alpha\operatorname{Re}J}$ can be positive at all integers $J\ge 0$ and negative on $(2+\epsilon_1,2+\epsilon_2)$); Gribov's elastic-unitarity continuation (`2006.08221`) holds only in the diagonal 2-body elastic window of a gapped process (fails for massless externals, $i\neq j$, and inelastic $O(g^4)$ closed-string cut); multi-sheet factorisation fails because no spin-$(2+x)$ Hilbert space exists off isolated Regge poles.
4. *Explicit counterexample (**computed**):* $s$-$t$-$u$ crossing-symmetric, zero-subtraction ($O(1/t)$), mass-gapped Mandelstam amplitude with smooth compact double spectral density $\rho(s',t')=\epsilon\sum_{a,b=1}^3 M_{ab}\phi_a(s')\phi_b(t')$ at $m_{1,3}^2=e^{\mp 2.5}m_2^2$, width $10^{-4}$ (no double poles; extends to rank-1 factorised $N\times N$ matrix $v_i v_j A$), $M_{12}=1,M_{22}=-70.779,M_{23}=19173.3,M_{11},M_{33}\ge 0$. For small $\epsilon>0$, exact nonperturbative unitarity $0<\rho_{\text{ph}}|a_J|^2\le\operatorname{Im}a_J<1$ holds at **all** integer $J\ge 0$ in all channels ($\min_{0\le J\le 40}=2.87\times 10^{-11}$), yet $\operatorname{Im}_s\tilde a_{2.05}(m_2^2)\propto -6.86\times 10^{-4}<0$. An even-spin variant ($J_1=2.05,J_2=3.95,\beta=4$) drives $P^2\cdot\text{RHC}(\tilde a_{2.5})$ strictly negative ($-0.097,-0.422,-0.513$ at $P^2=0.05,0.3,1.0$), violating Step A1.

## 5. Sharpness example $F=(k/2)/((x+P^2)^2+P^2)$

**Argued & computed.** E0, E2, I2, I3 hold; partial fractions give a positive pole at $\mu_-^2\approx x^2\in[0,M^2]$ and negative pole at $\mu_+^2\ge 1$ in $H$ (allowed for $i\neq j$). Its inverse Laplace transform $f(u,P)=\frac{k}{2}e^{-uP^2}\sin(uP)/P$ has strictly positive 3D Fourier transform $(4\pi u)^{-3/2}e^{-k^2/(4u)}\frac{ku}{2}e^{-u/4}\sinh(k/2)/(k/2)$, so by Bochner–Schoenberg on $S^2$, $a_l(f)>0$ for all $l\ge 0$ and $a_l(f)/a_l(f_T)$ increases with $l$, proving $a_l(f)>a_l(f_T)$ for all $l\ge 0$ once $u\ge 3.416$ (**computed** $b=0$ ratio $0.9991\to 1.0006$ across $3.41\text{–}3.42$; exact Legendre $\min a_l(f-f_T)=3.73\times 10^{-16}$). Patching $u<3.42$ by $f_T$ preserves $R_-(x)>0$ for all $x\ge 0$ (**computed** $\min R_-=0.2236$), cancels $F_T$'s pole, and sends $K(t',P^2)/K(t',0)-1$ into $H$ as $O(P^2)$. Thus $\frac{1}{2}$ is formally sharp (full $s$-$t$ crossing untested; $\alpha_\pm=2-P^2\pm iP$ has a $\sqrt{-s}$ branch point at $s=0$).

## 6. Proposition 1 and Theorem KK

**Proposition 1 (computed & argued).** Survives. Ex. 1 gives $-k/P^2+k/4+O(P^2)$. Ex. 2 has exact positive Legendre waves for $u\ge 3.42a$ by §5. Ex. 3 telescopes to $k/(P^2+M_s^2)$ (repair `:68`: state $n\ge 0$), satisfies E0, E2, I2, I3, $t$-$u$ crossing, $\sqrt{\ln t'}$ range, and finite-energy Legendre positivity (**computed** $\min\sqrt{2}e^{-\alpha}I_{l+1/2}(2\alpha)/I_{l+1/2}(\alpha)=1.00000000$), proving E1 is essential.

**Theorem KK (`:74-79`) — Repairable.** Lines `:75,77` omit $\alpha_i'(0)\neq 0$, silently assumed at `:79`. **Computed counterexample:** $F=\frac{2k}{x+P^2}-\frac{2kP^2}{x+P^4}$ satisfies R1, R2, I2, I3, $F(x,0)\ge F_T(x,0)$, and $\langle F\rangle=\frac{kn}{2}\ln(1/x)+O(1)$ (**computed** slope $1.0016$), yet $F(0,P)=0$ ($\kappa^2=0$). *Repair:* add $\alpha_i'(0)\neq 0$ for $\alpha_i(0)=2$ to R2, and restrict $\lambda$ to R2's domain and $<2m_{\min}$.

## 7. Novelty (arXiv, generic queries)

Graviton-pole smearing (`2102.08951`, `2202.08280`, `2411.04857`), Regge poles in dispersion relations (`2007.15009`, `2205.13332`, `2212.04975`), the converse Tauberian theorem (`2410.21499`), spin-continued elastic unitarity (`2006.08221`), and sign-changing double spectral densities are known. Lower-bounding $\kappa_4^2$ from a known absorptive subset via non-integer moments and the Part B doubling bound $q\le 2$ (plus sharp $\frac{1}{2}$ and Prop. 1) appears new.

## 8. Comparison with `attack83` and `attack84`

- **Agreements:** Comparison positivity, LL Part A, $\frac{1}{2}$ sharpness, Prop. 1.
- **New vs `attack84`:** Diagnosed alternating-sign kernel failure in Part B Step 2 and proved the Martin-induction repair; proved sharpness analytically for all Legendre $l$ and $u\ge 3.42$ truncation; refuted deriving E1 from two-channel positivity + factorisation.
- **Disagreement with `attack83`:** `attack83` §4 claimed zero slopes in multi-trajectory KK can be dropped because a positive-definite function without a $P^2$ term is constant. That fails for two trajectories: $2/(x+P^2)-2P^2/(x+P^4)$ has a non-zero negative $P^2$ derivative at $P=0$, so $\alpha_i'(0)\neq 0$ must enter R2.

## 9. Ratings

Scale: 10 Nobel, 8–9 field-defining, 6–7 strong top-venue, 4–5 solid, 1–3 incremental.

- **Theorem LL:** **4.5 / 10.** Sharp 4D analysis (Part B + $\frac{1}{2}$ sharpness + Prop. 1), limited by E1 being underivable from two-channel axioms and Step 2 needing Martin repair.
- **Whole chain:** **5.0 / 10** (below 5.5 in `attack83`/`attack84` since the E1 counterexample closes the natural route to removing E1). Cohesive once repaired, but M1 + M3 nearly encode $T^6$ D-branes and outputs match known string theory.
- **To raise:** To **6**, replace E1 by a physical integer-spin/monodromy condition ruling out Prop. 1 (using input beyond two-channel unitarity + factorisation), or derive a non-$T^6$/non-SUSY bound. To **7+**, drop M1 or M3.
