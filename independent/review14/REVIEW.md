# Independent Referee Report on Theorem 14 (`MULTIPARTICLE.md`)

**Target:** Theorem 14 ("All $n$, weak Regge behaviour") in `multiparticle/MULTIPARTICLE.md`, together with the dependencies it invokes: hypotheses H1–H4 (Section 1), Theorem 6 step 5, Theorem 9 steps 1–3, Theorem 10, and Theorem 12.

---

## 1. Overall Verdict

**The mathematical conclusion of Theorem 14 is TRUE** (subject to one wording clarification: the joint bound and Regge behaviour apply to the external-scalar amplitudes $A_n$, whereas words containing external massive spinning states $\Phi_{m,j}$ satisfy H1–H4 only — as the text itself notes in *"What it does not have"* after the proof). **However, the proof AS WRITTEN does NOT establish the theorem**: it contains **six repairable gaps** (items b, d, e, h, i, j) and **one false intermediate claim** in Class 3 of the single-channel Regge proof (which does not break the final result). Every gap can be repaired without altering the graph sum or building blocks, provided:

1. the smoothing cutoff $\eta \in C_c^\infty(\mathbb{R})$ is real-valued and equal to $1$ on an open neighbourhood of $0$ in $\mathbb{R}$;
2. in step 4 ($P_b$), smoothing is applied jointly to the bounded holomorphic product $x^m N_m(Y_{b'}; y) k_N(P_m x Y_{b'}) \prod_{i=1}^4 k_N(P_m x y_i^2)$ on $\{\operatorname{Re} Y_{b'} > 0, \operatorname{Re} y_i > 0\}$ (not merely to $k_N$ alone, unless extra Schwartz-tail bounds are supplied), and external legs evaluate this *already-smoothed* function at $y_i = 0$;
3. the scale parameters $P_m$ are chosen to grow super-exponentially relative to the level-$m$ constants from $N_m$, $k_{4m+8}$, and $\eta^{(m+2)}$ (not merely fast enough for $\operatorname{Re} Y_b \ge \delta$).

No fatal obstruction was found after sustained adversarial attempts to break each step analytically and numerically.

---

## 2. Summary Table (Items a–j)

| Item | Component | Verdict | Severity of issues |
|---|---|---|---|
| **a** | $k_N(\xi)$: cut-plane bound, flatness at $0$, decay at $\infty$ | **CORRECT** | None |
| **b** | Smoothing (step 2): entireness, Taylor series at $0$, uniform bound, Regge limit, $xY$ & $y_i^2$, products $N_m \cdot k$ | **GAP, repairable** | Repairable (5 missing arguments + ambiguity on products & $y_i=0$ order of operations) |
| **c** | Dressed propagator $p_b$: poles, residue, growth for $\operatorname{Re} Y_b < 0$ | **CORRECT** | Minor omission (analytic continuation to $\operatorname{Re} Y_b \le 0$ not written out; follows directly from repaired (b)) |
| **d** | Massive exchange $P_b$: weight count, absorption, convergence on $\operatorname{Re} \ge \delta$ and compacta, residues | **GAP, repairable** | Repairable (compacta convergence fails under the stated $\operatorname{Re} \ge \delta$ estimate; needs separate compacta bound + super-exponential $P_m$) |
| **e** | Contact term $E$: entire, bounded, fixed-$Y_s$ asymptotics (incl. $\operatorname{Re} Y_s \le 0$, complex) | **GAP, repairable** | Repairable + wording (step 6 omits $\operatorname{Re} Y_s < 1$; Theorem 10 only proved for real $Y_t > 0, r > 0$; $P$ terms $m \le -\operatorname{Re} Y_s$ need analytic continuation) |
| **f** | Combinatorics of $(S, J)$: level-0 and level-$m$ factorisation, neighbouring chords, $Y_a$-dependence, $y_i$, dihedral/reflection with spins | **CORRECT** | Minor caveat (must keep smoothed $y_i$ at $y_i=0$ on external legs; reflection with spins not explicitly checked in text) |
| **g** | Joint bound on $\operatorname{Re} Y_X \ge \delta$ | **CORRECT** | None (conditional on (b), (d), (e)) |
| **h** | Single-channel Regge limit: 3 classes, boundedness, finite $\beta_a$, domain $\operatorname{Re} Y_a < 1$ | **GAP, repairable** (contains one **WRONG** sub-statement) | Repairable (Class 3 claim "fall by a further $\lambda^{-\operatorname{Re} Y_b}$" is false for $\operatorname{Re} Y_b > 2$; Class 2 boundedness for $\operatorname{Re} Y_a \le 0$ not justified) |
| **i** | Several-channel Regge claim: chords crossing two $a_i$, exponentials vs powers | **GAP, repairable** | Repairable (one-sentence proof overlooks shared crossing chords and partners crossing two $a_i$; theorem statement is true even *without* power-related rates, while $0 < \operatorname{Re} Y_{a_i} < 1$ is sharp) |
| **j** | Positivity and H1–H4 for words with external massive states (incl. all-massive) | **GAP, repairable** (plus **wording**) | Repairable + wording (general multi-$\Phi$ words and the $n_\varphi \ge 2$ selection rule not spelled out; statement wording conflates H1–H4 for all words with bounds for external-$\varphi$ amplitudes) |

---

## 3. Detailed Item-by-Item Analysis

### (a) $k_N(\xi)$ — **CORRECT**

With $q = \xi^{-1/4}$ (principal branch on $\mathbb{C} \setminus (-\infty, 0]$), differentiating $k_N(\xi) = 1 - e^{-q}\sum_{i<N} q^i/i!$ with respect to $q$ gives $k_N'(q) = e^{-q} q^{N-1}/(N-1)!$, hence the exact integral representation
$$k_N(\xi) = \frac{1}{(N-1)!} \int_0^q t^{N-1} e^{-t} \, dt.$$
On $\mathbb{C} \setminus (-\infty, 0]$ we have $|\arg \xi| < \pi$, so $|\arg q| < \pi/4$ (and $|\arg q| \le \pi/4$ on the closure of the cut plane), giving $\operatorname{Re} q \ge |q|/\sqrt{2} > 0$.
- **Boundedness:** $|k_N(\xi)| \le 1 + \sum_{i<N} \sup_{u \ge 0} (u^i e^{-u/\sqrt{2}}/i!) < \infty$ uniformly on the cut plane.
- **Decay at $\infty$:** Integrating along the straight segment $[0, q]$ where $\operatorname{Re} t \ge 0$ gives the *global* inequality
  $$|k_N(\xi)| \le \frac{|q|^N}{N!} = \frac{|\xi|^{-N/4}}{N!} \qquad \forall \xi \in \mathbb{C} \setminus (-\infty, 0].$$
- **Flatness at $0$:** $|k_N(\xi) - 1| \le e^{-|\xi|^{-1/4}/\sqrt{2}} \sum_{i<N} |\xi|^{-i/4}/i! = O(\xi^\infty)$ uniformly on the cut plane, and every derivative $k_N^{(m)}(\xi)$ ($m \ge 1$) is $e^{-q}$ times a Laurent polynomial in $\xi^{1/4}$, so $k_N^{(m)}(\xi) \to 0$ faster than any power of $\xi$ as $\xi \to 0$ and also decays as $O(\xi^{-N/4 - m})$ as $\xi \to \infty$ (hence $k_N^{(m)}$ is bounded on $\mathbb{C} \setminus (-\infty, 0]$).

*Computer check (`test_analytic.py`, Test A):* Verified for $N = 8$ on a cut-plane grid up to $\arg \xi = \pm 3.141$: $\max |k_8| = 3.460$, $\max |k_8(\xi)| / (|\xi|^{-2}/8!) = 0.939 \le 1$, and $|k_8(x e^{i\theta}) - 1|$ drops to $10^{-16}\text{--}10^{-31}$ by $x = 10^{-8}$.

---

### (b) Smoothing (step 2) — **GAP, repairable**

**Exact sentences concerned:**
- Theorem 14, step 2: *"A bounded holomorphic function on $\operatorname{Re} Y \ge 0$ is replaced by its convolution in $\operatorname{Im} Y$ with a fixed Schwartz kernel, that is, its Laplace transform is multiplied by a compactly supported function equal to 1 near 0. The result is entire, has the same Taylor series in $x$ at 0, the same bound up to a constant, and the same limit in $\xi = \lambda x$. On $\operatorname{Re} Y \ge -c$ it is bounded by $C_c$ times the old bound. All functions of crossing variables and of the $y_i$ below are smoothed."*
- Theorem 9, step 3: *"A bounded holomorphic function on $\{\operatorname{Re} Y_i > 0\}$ is the Laplace transform of a distribution on $s_i \ge 0$. Multiply that by $\prod \chi(s_i)$, $\chi$ smooth, compactly supported and 1 near $[0,1]$. The result is entire in every $Y_i$. It is a convolution with an integrable kernel, so it is still bounded on $\operatorname{Re} Y_i \ge 0$, uniformly in $t$. Its Taylor coefficients at $t = 0$ are unchanged, since they are transforms of derivatives of $\delta(s)$ at $s = 0$."*

**Why the proof as written has gaps (all repairable):**

1. **Taylor series at $x = 0$ is not proved.** Theorem 9 step 3 only checks that smoothing acts as the identity on polynomial Taylor coefficients (inverse Laplace transforms of $\delta^{(k)}(s)$). It never proves that smoothing commutes with taking the Taylor expansion at $x = 0$, i.e., that the remainder $R_m(x, Y)$ stays $O(x^{m+1})$ after smoothing — nor does it prove this at $\operatorname{Re} Y \le 0$. Moreover, Theorem 9 step 3 says *"convolution with an integrable kernel"*; an integrable non-Schwartz kernel (e.g., $\widehat{\eta}(u) = O(|u|^{-2})$) would **destroy** $C^\infty$ smoothness in $x$ at $x = 0$ because the tail $\int_{|u| > x^{-1/2}} |\widehat{\eta}(u)|\,du$ would be $O(x^{1/2})$.
   *Repair:* Require $\eta \in C_c^\infty([-A, A])$ real-valued with $\eta \equiv 1$ on an open neighbourhood $[-a, a]$ of $0$ in $\mathbb{R}$, so $\widehat{\eta} \in \mathcal{S}(\mathbb{R})$ is Schwartz and $\widetilde{F}(\overline{Y}) = \overline{\widetilde{F}(Y)}$. For $Y = \sigma + i\omega$ and any $\sigma_0 > \max(0, \sigma)$, writing $\eta_\Delta(s) = \eta(s) e^{s\Delta}$ ($\Delta = \sigma_0 - \sigma \ge 0$) gives
   $$\widetilde{F}(\sigma + i\omega) = \frac{1}{2\pi} \int_{\mathbb{R}} F\big(\sigma_0 + i(\omega + w)\big)\, \widehat{\eta_\Delta}(-w)\, dw.$$
   For $F_x(Y) = k_N(x Y)$ (or $Y^\alpha k_N(x Y)$), the moments of $\widehat{\eta_\Delta}$ reproduce polynomials exactly: $\frac{1}{2\pi}\int (\sigma_0 + i(\omega+w))^\alpha \widehat{\eta_\Delta}(-w)\,dw = Y^\alpha$. Splitting the integral for $\widetilde{F_x}(Y) - Y^\alpha$ (and its $x$-derivatives) at $|w| = x^{-1/2}$: on $|w| \le x^{-1/2}$, $|k_N^{(j)}(x(\sigma_0+i(\omega+w))) - \delta_{j0}| = O(\exp(-c x^{-1/8}))$; on $|w| > x^{-1/2}$, $|k_N^{(j)}|$ is uniformly bounded and the Schwartz tail of $(1+|w|)^{\alpha+j}\widehat{\eta_\Delta}(-w)$ is $O(x^\infty)$. Thus $\widetilde{F_x}(Y) = Y^\alpha + O(x^\infty)$ with all $x$-derivatives vanishing at $x = 0$, uniformly on compacta in $Y \in \mathbb{C}$.

2. **Legitimacy of the Laplace cutoff for $x Y$ ($x \to 0$) and for $y_i^2$ arguments.**
   - For $x > 0$ fixed, $F_x(Y) = k_N(x Y) \in H^\infty(\mathbb{C}_+)$ with boundary value $k_N(i x \omega) \in L^1(\mathbb{R}) \cap C^\infty(\mathbb{R})$ (for $N \ge 8$, since $|k_N(i\omega)| \le C(1+|\omega|)^{-2}$ and all derivatives vanish at $\omega = 0$). Hence its inverse Laplace transform $T_x(s) = x^{-1} T_1(s/x)$ is actually a continuous function on $[0, \infty)$ decaying faster than any power of $1/s$ as $s \to +\infty$, with $\int_0^\infty T_1 = 1$ and $\int_0^\infty t^m T_1(t)\,dt = 0$ for all $m \ge 1$. Multiplying $T_x(s)$ by $\eta(s)$ is therefore completely legitimate for every $x > 0$, and $\widetilde{F_x}(Y) = \int_0^\infty \eta(xt) T_1(t) e^{-xtY}\,dt = 1 + O(x^\infty)$ directly.
   - For $k_N(P_m x y_i^2)$, the text never checks that $y_i \mapsto k_N(P_m x y_i^2)$ is holomorphic on $\operatorname{Re} y_i > 0$ or whether the $\sqrt{x}$ scaling produces half-integer powers of $x$ at $x = 0$.
   *Repair:* For $\operatorname{Re} y_i > 0$, $|\arg y_i| < \pi/2 \implies |\arg(y_i^2)| < \pi$, so $P_m x y_i^2$ lies in the cut plane and $q = (P_m x)^{-1/4} y_i^{-1/2}$ is single-valued and holomorphic on $\operatorname{Re} y_i > 0$, with $C^\infty$ boundary value on $y_i = i\omega$ (at $\omega = 0$, all $\omega$-derivatives from $\omega \to 0^\pm$ vanish like $\exp(-c|\omega|^{-1/2})$). Its inverse Laplace transform is $(P_m x)^{-1/2} T_2(s/\sqrt{P_m x})$ with $T_2(t) = O(t^{-\infty})$ and $\int_0^\infty t^m T_2(t)\,dt = 0$ for *all* $m \ge 1$ (both odd and even). Consequently $\widetilde{k_N(P_m x (\cdot)^2)}(y_i) = 1 + O(x^\infty)$ and $\widetilde{y_i^{\beta_i} k_N(P_m x (\cdot)^2)}(y_i) = y_i^{\beta_i} + O(x^\infty)$ with **no** half-integer powers of $x$.

3. **Products ($N_m$ times $k$ factors) are not explicitly addressed.** Step 2 states a lemma for a *bounded* holomorphic function, while step 4 writes $x^m N_m(Y_{b'}; y) k(P_m x Y_{b'}) \prod_i k(P_m x y_i^2)$ and step 2 only says *"All functions of crossing variables and of the $y_i$ below are smoothed."*
   - **Method A (joint smoothing of the product):** Because $N_m$ has weight $\le m$ and $x \le 2/(3P_m)$ on $\operatorname{supp}\chi(P_m x)$, the entire product $G_m(x; Y_{b'}, y) = x^m N_m(Y_{b'}; y) k_N(P_m x Y_{b'}) \prod_i k_N(P_m x y_i^2)$ IS bounded and holomorphic on $\{\operatorname{Re} Y_{b'} > 0, \operatorname{Re} y_i > 0\}$ with $\|G_m(x; \cdot)\|_{H^\infty(\mathbb{C}_+^5)} \le C_m P_m^{-m}$ uniformly in $x$. Smoothing $G_m$ in all five variables (which factorises monomial-by-monomial into $\widetilde{Y_{b'}^\alpha k_N(P_m x Y_{b'})} \prod_i \widetilde{y_i^{\beta_i} k_N(P_m x y_i^2)}$) directly inherits step 2's $m$-independent bound $C_c^5 C_m P_m^{-m}$ on $\{\operatorname{Re} Y_{b'} \ge -c, \operatorname{Re} y_i \ge -c\}$.
   - **Method B (smoothing $k$ alone, leaving $N_m$ outside):** Step 2's bounded-function lemma does not apply to $N_m \cdot \widetilde{k}\prod\widetilde{k}$ directly, because $N_m$ is unbounded; one needs an extra Schwartz-tail estimate (splitting the convolution at $|u| = |Y|/2$ and using $\int_{|u|>|Y|/2}|\widehat{\eta}(u)|du = O(|Y|^{-\alpha})$). This also works, but its $\operatorname{Re} \ge -c$ constant depends on $m$ and $c$ jointly.
   *Repair:* Specify Method A explicitly.

4. **Subtle order-of-operations requirement at $y_i = 0$ (external legs).** For $x > 0$, smoothing does **not** preserve the values $k_N(0) = 1$ or $0^\beta k_N(0) = 0$ at $y_i = 0$: e.g., numerically $|\widetilde{y^2 k_{12}(x y^2)}(0)| \approx 21.65$ at $x = 10^{-6}$ (dropping to $2.95 \times 10^{-10}$ at $x = 10^{-12}$). Therefore one **must** evaluate the smoothed $P_b$ at $y_i = 0$ on external legs (and in step 5 for $E$), rather than setting $y_i = 0$ before smoothing; otherwise $\lim_{Y_a \to 0} P_b(\dots; y_i = Y_a)$ would disagree with the external-leg $P_b$ and break level-0 factorisation.

5. **Bound on $\operatorname{Re} Y \ge -c$ and Regge limit in $\xi = \lambda x$ are stated without proof.**
   - *Repair for $\operatorname{Re} Y \ge -c$:* From the shifted-contour formula above with $\sigma_0 \to 0^+$, $|\widetilde{F}(\sigma + i\omega)| \le \|F\|_{H^\infty(\mathbb{C}_+)} \sup_{0 \le \Delta \le c} \frac{1}{2\pi}\|\widehat{\eta_\Delta}\|_{L^1(\mathbb{R})} = C_c \|F\|_{H^\infty(\mathbb{C}_+)}$.
   - *Repair for Regge limit:* At $Y = \lambda \eta_0$, $x = \xi/\lambda$, $|\lambda \eta_0 - i u| \ge \lambda \eta_0$ for all $u \in \mathbb{R}$, so the global cut-plane bound on $k_N$ yields $|\widetilde{F_{\xi/\lambda}}(\lambda \eta_0)| \le C \min(1, (\xi \eta_0)^{-N/4})$ uniformly in $\lambda > 0$ (giving domination on $\xi \ge 1$). For $\xi \in (0, 1)$ (needed for analytic continuation when $\operatorname{Re} Y_b \le 0$), splitting the $u$-integral at $|u| = \lambda/\sqrt{\xi}$ gives $|\widetilde{F_{\xi/\lambda}}(\lambda\eta_0) - 1| \le C e^{-c\xi^{-1/8}} + C_K \xi^{K/2} \lambda^{-K}$ for every $K > 0$, uniformly for $\lambda \ge 1$. Dominated convergence then yields the exact Regge limit for all $Y_b \neq 0$ with $\operatorname{Re} Y_b < N/4$.

*Computer check (`test_analytic.py`, Test B):* Implemented a concrete $C_c^\infty$ bump $\eta$ and verified polynomial reproduction (to $10^{-8}\text{--}10^{-10}$ including $\operatorname{Re} Y = -2$), $O(x^\infty)$ flatness of $\widetilde{k_8}(x; Y)$ at $\operatorname{Re} Y > 0, = 0, < 0$, $O(x^\infty)$ flatness of $\widetilde{k_8(x y^2)}(y)$ at $y = 0, 1.5, -1.2+0.5i$ (no $\sqrt{x}$ term), Method A product convergence $\widetilde{y^2 k_{12}(x y^2)}(y) \to y^2$ (to $10^{-9}$ at $x = 10^{-12}$), and Regge limit convergence to $1.5 \times 10^{-16}$.

---

### (c) Dressed propagator $p_b$ — **CORRECT** (modulo (b))

Once (b) guarantees $\chi(x)\prod_{b'}\widetilde{k_N}(x; Y_{b'}) - 1 = O(x^\infty)$ uniformly on compacta in $\{Y_{b'}\}$, writing
$$p_b(Y_b; \{Y_{b'}\}) = \frac{1}{Y_b} + \int_0^1 x^{Y_b - 1}\left(\chi(x)\prod_{b'}\widetilde{k_N}(x; Y_{b'}) - 1\right) dx$$
immediately extends $p_b$ meromorphically to all of $\mathbb{C}^{1 + \#\{b'\}}$ with its **only** pole at $Y_b = 0$, simple, with residue $1$.
- For $\operatorname{Re} Y_b \le 0$, $Y_b \neq 0$, splitting at $x = 1/\lambda$ cancels $1/Y_b$ identically and yields $p_b(Y_b; \{\lambda \eta_{b'}\}) = \lambda^{-Y_b}(c(Y_b, \eta) + o(1))$ for all $\operatorname{Re} Y_b < N/4 = 2$ (for one partner, $c(Y_b, \eta) = \eta^{-Y_b} \frac{\Gamma(N - 4 Y_b)}{\Gamma(N) Y_b}$).
- **Growth for $\operatorname{Re} Y_b < 0$:** At fixed $Y_{b'} > 0$ and $Y_b = -R \to -\infty$, $p_b(-R; Y') \sim -\frac{\Gamma(N + 4R)}{\Gamma(N) R}(Y')^R \sim (4R)^{4R}$ grows super-exponentially. This does not contradict any claim of Theorem 14 (the joint bound requires $\operatorname{Re} Y_X \ge \delta$, and the Regge limit holds $Y_a$ fixed). Note that for fixed $\operatorname{Re} Y_b < 0$ and $|\operatorname{Im} Y_b| \to \infty$, $p_b \to 0$ by Riemann-Lebesgue.

*Computer check (`test_analytic.py`, Test C):* Confirmed residue $1$ at $Y_b = 0$, finiteness at $Y_b = -1, -2$, Regge convergence $\lambda^{Y_b} p_b \to \text{const}$ at $Y_b = 0.4, 0.4+0.9i, -0.5, -0.5+1.1i, -1.5$, and exact agreement with $\frac{\Gamma(8+4R)}{7! R}(Y')^R$ at $R = 1, 2, 4, 6$.

---

### (d) Massive exchange $P_b$ — **GAP, repairable**

**Exact sentences concerned:**
- Theorem 14, step 4: *"On the support $x \le 2/(3 P_m)$, so each monomial of weight $w$ is at most $C_m (P_m^{-1})^{m-w} P_m^{-w} = C_m P_m^{-m}$, $C_m$ independent of $P_m$. For $P_m$ growing fast enough the sum converges to a function bounded on $\operatorname{Re} \ge \delta$, and also on compacta away from the poles. The poles are at $Y_b = -m$, $m \ge 1$, with residue exactly $N_m$."*

**What is right:**
- **Weight count:** With $q_i^2 = y_i - m^2$, $P = q_1 + q_2$, $P^2 = -(m^2 + m) \neq 0$ (since $m^2 > -1, m \ge 1$), $Q = q_2 + q_3$, $Y_{b'} = Q^2 + m^2$, $k_L = (q_1 - q_2)/2$, $k_R = (q_3 - q_4)/2$:
  $$k_{L\perp}^2 = \frac{y_1 + y_2}{2} - m^2 - \frac{P^2}{4} - \frac{(y_1 - y_2)^2}{4 P^2}, \qquad k_{L\perp} \cdot k_{R\perp} = -\frac{Y_{b'}}{2} + \frac{\sum y_i}{4} - \frac{m^2}{2} - \frac{P^2}{4} + \frac{(y_1 - y_2)(y_3 - y_4)}{4 P^2}.$$
  Assigning weight $1$ to $Y_{b'}$ and $1/2$ to each $y_i$, all three invariants $k_{L\perp}\cdot k_{R\perp}$, $k_{L\perp}^2$, $k_{R\perp}^2$ have weight $\le 1$. In $\{k_L^j \cdot k_R^j\}$, every term $(k_{L\perp}\cdot k_{R\perp})^{j-2r}(k_{L\perp}^2 k_{R\perp}^2)^r$ has weight $\le (j-2r) + 2r = j \le m$.
- **Absorption and $\operatorname{Re} \ge \delta$ convergence:** On $\{\operatorname{Re} Y_{b'} \ge 0, \operatorname{Re} y_i \ge 0\}$, each monomial of weight $w = \alpha + \frac{1}{2}\sum \beta_i \le m$ satisfies
  $$x^m |Y_{b'}^\alpha \prod y_i^{\beta_i} k_N(P_m x Y_{b'}) \prod k_N(P_m x y_i^2)| = x^{m-w} P_m^{-w} |(P_m x Y_{b'})^\alpha k_N(P_m x Y_{b'})| \prod |(P_m x y_i^2)^{\beta_i/2} k_N(P_m x y_i^2)| \le C_m P_m^{-m}$$
  since $N/4 = m + 2 > m \ge \max(\alpha, \beta_i/2)$ and $x \le 2/(3 P_m)$. After smoothing (Method A), integrating against $x^{\operatorname{Re} Y_b - 1}$ for $\operatorname{Re} Y_b \ge \delta$ gives $|T_m| \le \frac{\widetilde{C}_m}{\delta} P_m^{-m}$, summing uniformly for all $\delta > 0$ once $P_m \ge (2^m \widetilde{C}_m)^{1/m}$.

**Why the proof has a gap (repairable):**
- **Convergence on compacta away from the poles does NOT follow from the $\operatorname{Re} \ge \delta$ estimate.** When absorbing $Y_{b'}$ and $y_i$ into $x^w$, a weight-$m$ monomial uses up all $m$ powers of $x$, leaving $x^0 = 1$; on a compact set $K$ extending into $\operatorname{Re} Y_b \le 0$, the integral $\int_0^{2/(3P_m)} x^{\operatorname{Re} Y_b - 1}\,dx$ diverges at $x = 0$. Moreover, $P_m \ge (2^m \widetilde{C}_m)^{1/m}$ only guarantees exponential decay $2^{-m}$, which can be beaten by $R$-dependent growth of $\widetilde{H_m}$ on large compacta $|Y_b|, |Y_{b'}|, |y_i| \le R$.
- **Repair:** On $K_R = \{|Y_b|, |Y_{b'}|, |y_i| \le R\}$, do *not* absorb $Y_{b'}, y_i$ into $x^w$. Instead keep $x^m$ outside: $\widetilde{G_m}(x; Y_{b'}, y) = x^m \widetilde{H_m}(P_m x; Y_{b'}, y)$. Using $\sigma_0 = R + 1$ in the smoothing integral and integrating by parts $m + 2$ times on $\eta_\Delta(s) = \eta(s) e^{s\Delta}$ ($\Delta \in [1, 2R+1]$), we obtain $|\widetilde{H_m}(t; Y_{b'}, y)| \le E_m (2R + 2)^{5(m+2)} e^{10 A R}$ uniformly for $t \in [0, 2/3]$, where $E_m$ depends only on $m, N_m, \eta$, **not** on $R$ or $P_m$. For $m \ge R + 1$, $\operatorname{Re}(Y_b + m - 1) \ge 0$, so
  $$|T_m| \le E_m (2R + 2)^{5(m+2)} e^{10 A R} \frac{(2/(3 P_m))^{\operatorname{Re} Y_b + m}}{\operatorname{Re} Y_b + m}.$$
  Choosing $P_m$ to grow **super-exponentially** relative to $E_m^{1/m}$ (e.g., $P_m \ge m^2 E_m^{2/m}$), for $m \ge 2R$ we have $E_m (2R+2)^{5m} P_m^{R - m} \le ((2R+2)^5 / m)^m$, which converges uniformly on $K_R$ for **every** $R > 0$. The finitely many terms $1 \le m \le R$ are analytically continued via
  $$T_m = \frac{N_m(Y_{b'}; y)}{Y_b + m} + \int_0^1 x^{Y_b + m - 1}\Big(\chi(P_m x)\widetilde{H_m}(P_m x; Y_{b'}, y) - N_m(Y_{b'}; y)\Big) dx,$$
  where the integrand's bracket is $O(x^\infty)$ uniformly on compacta by repaired (b). Thus $T_m$ has its sole pole at $Y_b = -m$ (simple, residue $N_m$), and $P_b = \sum_{m \ge 1} T_m$ is meromorphic on $\mathbb{C}^6$ with simple poles only at $Y_b = -m$ ($m \ge 1$) of residue $N_m$.

*Computer check (`test_combinatorics.py`, Test 1):* Symbolically over $\mathbb{Q}(m^2, r)$ for $D \in \{3, 4, 5, 10\}$ and levels $m = 1, 2, 3, 4$, verified exact on-shell match $N_m(Y_{b'}; 0) = \rho_m(Y_{b'})$, maximum weight $= m$, and all four quadrilateral symmetries fixing $b$.

---

### (e) Contact term $E$ — **GAP, repairable** (plus wording)

**Exact sentences concerned:**
- Theorem 14, step 6: *"For fixed $Y_s$ and $Y_t = \lambda \to +\infty$, $E = c\lambda^{-Y_s} + O(1/\lambda) + o(\lambda^{-Y_s})$: $A_4$ by Theorem 10; $p(Y_s; Y_t)$ and $P(Y_s; Y_t)$ by the substitution $\xi = \lambda x$, the $m$-th term of $P$ being at most $C'_m P_m^{-(m+\operatorname{Re} Y_s)} \lambda^{-\operatorname{Re} Y_s}$; and the other two are $O((2/3)^\lambda)$, from the support of $\chi$."*
- Theorem 10: *"For $r > 0$, fixed $Y_t > 0$ not an integer, and $Y_s \to +\infty$, $A = \Gamma(Y_t)\Gamma(1-Y_t)\Gamma(1+r)/\Gamma(1+r-Y_t) \cdot Y_s^{-Y_t}(1+o(1)) + r/((Y_t-1)Y_s)(1+o(1))$."*

**Why it fails as written (3 repairable gaps):**

1. **Missing domain condition in step 6 (wording / counterexample at $Y_s = 1$).** Step 6 writes *"For fixed $Y_s$"* without restricting to $\operatorname{Re} Y_s < 1$ (or $Y_s \notin \mathbb{Z}_{\ge 1}$). **Concrete counterexample:** At $Y_s = 1$, $r > 0$, $A_4(1, \lambda) = \sum_{k \ge 0} \frac{r}{(r+k)(\lambda+k)} \sim \frac{r \log \lambda}{\lambda}$, whereas $p, P$ have no $\log\lambda/\lambda$ term, so $E(1, \lambda) \sim \frac{r\log\lambda}{\lambda} \neq c\lambda^{-1} + O(1/\lambda) + o(\lambda^{-1})$. (This does not break Theorem 14 because Theorem 14 requires $\operatorname{Re} Y_a < 1$, where $Y_a = 1$ is excluded.)
2. **Theorem 10 is invoked outside its proved domain.** Theorem 10 is stated and proved only for *real* $Y_t > 0$ (non-integer) and $r > 0$, whereas Theorem 14 needs $E(Y_s, \lambda)$ for *complex* $Y_s$, for $\operatorname{Re} Y_s \le 0$ ($Y_s \neq 0, -1, -2, \dots$), and for $r = 0$.
   *Repair:* For $r = 0$, Stirling's formula gives $A_4(Y_s, \lambda) = \Gamma(Y_s)\lambda^{-Y_s}(1 + O(1/\lambda))$ on $\mathbb{C} \setminus \mathbb{Z}_{\le 0}$. For $r > 0$, use the globally convergent tower series
   $$A_4(Y_s, \lambda) = \sum_{k=0}^\infty \frac{r}{r+k} \frac{\Gamma(Y_s+k)\Gamma(\lambda+k)}{k!\,\Gamma(Y_s+\lambda+k)}.$$
   For any $Y_s \in \mathbb{C} \setminus \mathbb{Z}_{\le 0}$ with $\operatorname{Re} Y_s < 1$: splitting at $k = \lambda$, for $k \le \lambda$ we have $|\lambda^{Y_s}\Gamma(\lambda+k)/\Gamma(Y_s+\lambda+k)| \le C_{Y_s} \max(1, 2^{-\operatorname{Re} Y_s})$ and $\frac{r}{r+k}|\frac{\Gamma(Y_s+k)}{k!}| = O((1+k)^{\operatorname{Re} Y_s - 2})$ is summable, giving $\Gamma(Y_s)\frac{\Gamma(1+r)\Gamma(1-Y_s)}{\Gamma(1+r-Y_s)}\lambda^{-Y_s}(1+o(1))$ by dominated convergence; for $k > \lambda$, the tail is $O(\lambda^{-1})$ (in fact $\frac{r}{(Y_s-1)\lambda}(1+o(1))$). Since $\operatorname{Re} Y_s < 1$, $O(1/\lambda) = o(\lambda^{-Y_s})$.
3. **Direct $\xi = \lambda x$ bound for $P(Y_s; \lambda)$ fails for $m \le -\operatorname{Re} Y_s$, and $P(\lambda; Y_s)$ for $\operatorname{Re} Y_s < 0$ needs the compacta/Method-A bound.** When $\operatorname{Re} Y_s \le -1$, the direct substitution $\xi = \lambda x$ only converges for $m > -\operatorname{Re} Y_s$; the finitely many terms $1 \le m \le -\operatorname{Re} Y_s$ must use the analytic continuation $T_m = \frac{N_m(\lambda; 0)}{Y_s + m} + \int_0^1 x^{Y_s + m - 1}(\dots - N_m)\,dx$, where $N_m/(Y_s+m)$ cancels $-\int_1^\infty$ and yields $\lambda^{-Y_s}(c_m + o(1))$ via the $\xi \in (0,1)$ bound of (b). For $m > -\operatorname{Re} Y_s$, the stated bound $C'_m P_m^{-(m+\operatorname{Re} Y_s)}\lambda^{-\operatorname{Re} Y_s}$ holds (with $C'_m$ having denominator $m + \operatorname{Re} Y_s$ and $2 - \operatorname{Re} Y_s$), and sums over $m$ for *all* fixed $\operatorname{Re} Y_s < 1$ provided $P_m$ is chosen super-exponential relative to $C'_m$. Finally, for $P(\lambda; Y_s, 0)$ with fixed $\operatorname{Re} Y_s = -c < 0$, Method A gives $|\widetilde{G_m}(x; Y_s, 0)| \le C_c C_m P_m^{-m}$ uniformly, yielding $|P(\lambda; Y_s, 0)| = O((2/3)^\lambda)$.

*Computer check (`test_E_and_regge.py`, Tests E1 and D/E2):* Verified $A_4(Y_s, \lambda)$ against $c(Y_s)\lambda^{-Y_s} + \frac{r}{(Y_s-1)\lambda}$ at $r = 0.7$ and $r = 0$ for 7 values of $Y_s$ including $0.4+1.3i$, $1.2i$, $-0.5$, $-0.5+0.8i$, $-1.4$ (relative error $O(1/\lambda)$ down to $10^{-5}$ at $\lambda = 10^4$), confirmed the $\frac{r\log\lambda}{\lambda}$ behaviour at $Y_s = 1$, confirmed cancellation of both the pole and $\log\lambda$ in $E$ at $Y_s = 0, -1$, and confirmed $\lambda^{Y_b} T_1(Y_b; \lambda) \to \text{const}$ at $Y_b = -1.5$ and $-1.5 + 0.7i$.

---

### (f) Combinatorics of $(S, J)$, factorisation, $y_i$, and reflection — **CORRECT**

Every combinatorial claim in Theorem 14 holds:
- **Level-0 factorisation ($Y_a = 0$):** Only graphs with $a \in S \setminus J$ have a pole. Partners of any $b \in S \setminus \{a\}$ join vertices of the two cells adjacent to $b$, both on the same side of $a$, so they never cross $a$. If $a$ is a side of a triangle on some $b \in J$, setting $Y_a = 0$ evaluates $P_b(\dots; y_i = Y_a)$ at $y_i = 0$, matching the external leg of the sub-polygon (using the order-of-operations rule noted in (b.4)).
- **Level-$m$ ($m \ge 1$) factorisation ($Y_a = -m$):** Only graphs with $a \in J$ have a pole. Because no triangle has two sides in $J$, $a$ cannot be a side of any other $b \in J$; nor can $a$ be a partner of any $b \in S$ (partners cross $b$) or a diagonal of any quad of $S$ ($a \in S$). Hence **no other factor depends on $Y_a$**. Neighbouring chords $a, b$ sharing a triangle cannot both lie in $J$, so their double massive residue is $0$, consistent with $\Phi\Phi\varphi = 0$.
- **Off-shell split & reflection with spins:** On $Y_a = -m$, $N_m = \sum_j g_{m,j}^2 \{k_L^j \cdot k_R^j\}$ splits into two vertices $g_{m,j}(z \cdot k_{L\perp})^j = g_{m,j}(z \cdot k_L)^j$ and $g_{m,j}(z^* \cdot k_R)^j$ because $z \cdot P = 0$. Reversing the cyclic order of a triangle sends $k_L = (q_1 - q_2)/2 \mapsto -k_L$, giving $(-1)^j = \eta_\Phi$ for external $\Phi_{m,j}$ and leaving $N_m$ (where both $k_L \leftrightarrow -k_R$) invariant, matching H4.

*Computer check (`test_combinatorics.py`, Test 2):* Independently enumerated all $(S, J)$ graphs for $n = 4, 5, 6, 7$ (counts 5, 20, 104, 546) and verified exhaustively: partner non-crossing, $Y_a$-independence for all $a \in J$, and exact level-0 and level-$m$ factorisation bijections on every chord.

---

### (g) Joint bound — **CORRECT** (conditional on (b), (d), (e))

On $\{\operatorname{Re} Y_X \ge \delta \text{ for all chords } X\}$, every chord variable has $\operatorname{Re} Y_X \ge \delta > 0$ and every external edge has $y_i = 0$ ($\operatorname{Re} y_i = 0$). Hence $|p_b| \le C/\delta$, $|P_b| \le C'/\delta$, and $|E| \le C''_\delta$ uniformly, and $A_n$ is a finite sum of products of these bounded factors.

---

### (h) Single-channel Regge limit — **GAP, repairable** (contains one **WRONG** sub-statement)

**Exact sentences concerned:**
- Class 2: *"$S$ contains a chord crossing $a$. Its variable is $\lambda\eta$, so its propagator is $O((2/3)^{\lambda\eta})$, and the rest is bounded."*
- Class 3: *"Dressed propagators next to that quadrilateral can have partners that cross $a$; they then fall by a further $\lambda^{-\operatorname{Re} Y_b}$."*

**What is right:**
- The three classes ($a \in S$; some $c \in S$ crosses $a$; $a$ is a diagonal of a unique quadrilateral $Q$ of $S$) are exhaustive and mutually exclusive.
- The domain $\operatorname{Re} Y_a < 1$, $Y_a \neq 0, -1, -2, \dots$ is exact: for $r > 0$, $A_4$ has $\frac{r\log\lambda}{\lambda}$ at $Y_a = 1$ and $\frac{r}{(Y_a-1)\lambda}$ dominating $\lambda^{-Y_a}$ for $\operatorname{Re} Y_a > 1$; for $\operatorname{Re} Y_a < 1$, $1/\lambda = o(\lambda^{-Y_a})$ and $N/4 = 2 > 1 > \operatorname{Re} Y_a$ so $p_a$ and $P_a$ do not saturate.
- The limit coefficient $\beta_a$ is finite (coming from Class 1, plus Class 3 at $n = 4$).

**Issues found:**
1. **WRONG sub-statement in Class 3 (repairable, does not break theorem):** The claim *"they then fall by a further $\lambda^{-\operatorname{Re} Y_b}$"* is **false** whenever $\operatorname{Re} Y_b > N/4 = 2$ (which is allowed, since Theorem 14 only fixes $\operatorname{Re} Y_b > 0$) and $b$ has a single partner crossing $a$.
   - *Concrete counterexample:* Take $n = 5$, $a = (1, 4)$, $S = \{(1, 3)\}$ (quad $Q = (1, 3, 4, 5)$ with diagonal $a$ and internal side $b = (1, 3)$), and $Y_b = 3.5$. Here $b$ has two partners: $(2, 4)$ (fixed) and $(2, 5)$ (crosses $a$, $Y_{25} = \lambda \eta_{25}$). Since $k_8(\xi) = \frac{\xi^{-2}}{8!}(1 + O(\xi^{-1/4}))$, the integral $p_b(3.5; Y_{24}, \lambda\eta_{25})$ is dominated by $x = \Theta(1)$ and behaves as $\frac{(\lambda\eta_{25})^{-2}}{8!}\int_0^{2/3}\chi(x)x^{1/2}\widetilde{k_8}(x;Y_{24})\,dx = \Theta(\lambda^{-2})$, **not** $O(\lambda^{-3.5})$. (Confirmed numerically in `test_analytic.py`, Test C: $\lambda^2 p_b(3.5; \lambda) \to 5.872 \times 10^{-6}$.)
   - *Repair:* Replace *"fall by a further $\lambda^{-\operatorname{Re} Y_b}$"* by *"fall by $O(\lambda^{-\min(\operatorname{Re} Y_b, 2)} \log\lambda) = o(1)$."* Since $\operatorname{Re} Y_b > 0$, this is still $o(1)$, so every Class 3 graph for $n \ge 5$ (where $Q$ has at least one internal side $b$) still contributes $o(\lambda^{-Y_a})$ (zero to $\beta_a$).
2. **Unjustified boundedness in Class 2 when $\operatorname{Re} Y_a \le 0$ (repairable):** When $c \in S$ crosses $a$, $a$ itself can be a partner of $c$ (either in $p_c$ or in $P_c$, possibly simultaneously with a side $y_i$ of $P_c$ crossing $a$ and growing like $\lambda$). The text does not justify why $P_c$ remains $O((2/3)^{\lambda\eta_c})$ when $\operatorname{Re} Y_a = -c_0 \le 0$.
   - *Repair:* Under Method A smoothing (item (b)), $|\widetilde{G_m}(x; Y_a, y)| \le C_{c_0} C_m P_m^{-m}$ uniformly for $\operatorname{Re} Y_a \ge -c_0$, $\operatorname{Re} y_i \ge 0$, with $C_{c_0}$ independent of $m$ and $\lambda$; integrating over $x \in [0, 2/(3P_m)]$ yields $|P_c| = O((2/3)^{\lambda\eta_c})$. Meanwhile every chord $b \in S$ not crossing $a$ and every quad diagonal in Class 2 has $\operatorname{Re} Y \ge \delta > 0$, so all remaining factors are $O(1)$ by the joint bound.

---

### (i) Several-channel claim — **GAP, repairable**

**Exact sentences concerned:**
- Statement: *"The same holds for several compatible channels $a_1, \dots, a_k$ at once, with $0 < \operatorname{Re} Y_{a_i} < 1$ and crossing variables of order $\prod \lambda_i$ over the $a_i$ they cross (the $\lambda_i$ growing at power-related rates): $A_n = O(\prod \lambda_i^{-\operatorname{Re} Y_{a_i}})$."*
- Proof: *"For several channels the same count applies to each $a_i$ separately, because each $a_i$ is either in $S$, or the diagonal of its own quadrilateral, or crossed by a chord of $S$."*

**Why the one-sentence proof is a gap (repairable):**
1. **A chord $c \in S$ can cross two or more of the $a_i$** (e.g., $n = 5$, $a_1 = (1, 3)$, $a_2 = (1, 4)$, $S = \{(2, 5)\}$ where $(2, 5)$ crosses both $a_1$ and $a_2$; at $n = 7$, this occurs in $42{,}532$ of $76{,}440$ pairs of compatible sets and graphs). Likewise, $S$ can contain a chord $c$ crossing $a_1$ only while $a_2 \in J$ has $c$ as one of its four sides $y_i$ (e.g., $n = 6$, $a_1 = (1, 3)$, $a_2 = (1, 5)$, $S = \{(1, 5), (2, 5)\}$, $J = \{(1, 5)\}$). Thus the $a_i$ do not simply receive independent single-channel counts.
2. **A partner $b'$ of $a_i \in S \setminus J$ can cross another $a_j$** (e.g., $n = 5$, $a_1 = (1, 3)$, $a_2 = (1, 4)$, $S = \{(1, 3)\}$, where partner $(2, 5)$ of $a_1$ has $Y_{25} = \lambda_1 \lambda_2 \eta_{25}$; occurs $2{,}632$ times at $n = 7$). This produces $p_{a_1} = O((\lambda_1 \lambda_2)^{-\operatorname{Re} Y_{a_1}})$, which is bounded by $O(\lambda_1^{-\operatorname{Re} Y_{a_1}})$ **only because $\operatorname{Re} Y_{a_1} > 0$**. Indeed, if $\operatorname{Re} Y_{a_1} < 0$ (e.g., $Y_{13} = -0.5, Y_{14} = 0.5$ at $n = 5$, $\lambda_2 = \lambda_1^2$), this single graph exceeds $\lambda_1^{-\operatorname{Re} Y_{13}} \lambda_2^{-\operatorname{Re} Y_{14}}$ by a factor $\lambda_2^{+0.5} \to \infty$ (verified numerically in `test_E_and_regge.py`, Test I), proving that $0 < \operatorname{Re} Y_{a_i} < 1$ is sharp.
3. **Why the bound IS true (and even without power-related rates!):**
   - *Case 1: Some chord $c \in S$ crosses at least one $a_j$.* Since $0 < \operatorname{Re} Y_{a_i} < 1$ and all other non-crossing variables have $\operatorname{Re} > 0$, **every** chord variable of the $n$-gon has $\operatorname{Re} Y_X \ge \delta > 0$. By the joint bound (g), every factor in the graph except $c$ is $O(1)$, while $c$ gives $O((2/3)^{\eta_c \lambda_j})$. Under power-related rates ($\lambda_i \le C \lambda_j^M$), $(2/3)^{\eta_c \lambda_j} = o(\prod_{i=1}^k \lambda_i^{-\operatorname{Re} Y_{a_i}})$.
   - *Stronger observation (power-related rates not even needed!):* Even without power-related rates (assuming only $\lambda_i \ge 1$), partition $\{a_1, \dots, a_k\}$ into $A_{\text{cross}}$ (those crossed by some chord of $S$) and $A_{\text{uncross}}$ (the rest). Each $a_i \in A_{\text{uncross}}$ maps to its own distinct factor ($p_{a_i}$, $P_{a_i}$, or $E_{Q_i}$) whose crossing partner/diagonal carries $\Lambda_i \ge c \lambda_i$ (and in $P_{a_i}$, smoothed $k_N$ still gives $|T_m| \le C_m P_m^{-m-\operatorname{Re} Y_{a_i}} \Lambda_i^{-\operatorname{Re} Y_{a_i}}$ even if a side $y_r$ grows), yielding $O(\lambda_i^{-\operatorname{Re} Y_{a_i}})$ because $\operatorname{Re} Y_{a_i} > 0$. For $A_{\text{cross}}$, pick a minimal cover of $A_{\text{cross}}$ by chords $c_1, \dots, c_s \in S$; since $Y_{c_\alpha} \ge \eta_{c_\alpha} \prod_{a_i \text{ crosses } c_\alpha} \lambda_i =: \eta_{c_\alpha} u_\alpha$ and $(2/3)^{\eta_{c_\alpha} u_\alpha} \le C u_\alpha^{-1} \le C \prod_{a_i \text{ crosses } c_\alpha} \lambda_i^{-\operatorname{Re} Y_{a_i}}$ (using $0 < \operatorname{Re} Y_{a_i} < 1$ and $\lambda_i \ge 1$), multiplying over $c_1, \dots, c_s$ bounds $A_{\text{cross}}$ by $O(\prod_{a_i \in A_{\text{cross}}} \lambda_i^{-\operatorname{Re} Y_{a_i}})$ with all remaining factors $O(1)$ by the joint bound.
   - *Case 2: No chord of $S$ crosses any $a_i$.* Because $a_1, \dots, a_k$ are pairwise compatible, no two can be diagonals of the same quadrilateral. Geometrically, for any $a_i \in J$ or quad diagonal $a_i \notin S$, its unique partner / opposite diagonal lies inside a quadrilateral bounded by chords of $S$ and boundary edges, so no $a_j$ ($j \neq i$) can cross it without crossing a chord of $S$. For $a_i \in S \setminus J$, every partner $b'$ crosses $a_i$ so $Y_{b'} \ge c \lambda_i$, giving $|p_{a_i}| = O(\lambda_i^{-\operatorname{Re} Y_{a_i}})$ since $\operatorname{Re} Y_{a_i} > 0$. All other factors are $O(1)$ by the joint bound.

*Computer check (`test_combinatorics.py`, Test 4):* Exhaustively checked all compatible 2- and 3-channel sets across all graphs for $n = 5, 6, 7$ ($180$ compatible sets $\times$ up to $546$ graphs): confirmed every uncrossed $a_i$ maps to a distinct factor, no partner of a $J$-chord or opposite diagonal of a quad crosses another $a_j$ when no chord of $S$ crosses any $a_r$, and identified the exact counts of shared crossings and multi-crossing partners.

---

### (j) Positivity and amplitudes with external massive states — **GAP, repairable** (plus **wording**)

**Exact sentences concerned:**
- Statement: *"Then amplitudes $A_n$ exist for all $n$ (and for all words of external states) with H1–H4, whose $\varphi\varphi\varphi\varphi$ member is exactly $A_4$, with the joint bound of Theorem 12, and with Regge behaviour in every channel of every $n$..."*
- Factorisation: *"This defines the amplitudes with external $\Phi$, one positive-norm state for each $g_{m,j}^2 > 0$; couplings with two or more $\Phi$ in one vertex are zero."*

**Assessment:**
- **Positivity:** For any $(m^2, r, D)$ at which $A_4$ is unitary (non-negative partial-wave coefficients $g_{m,j}^2 \ge 0$), taking one positive-norm symmetric traceless tensor state $\Phi_{m,j}$ per $(m, j)$ with $g_{m,j}^2 > 0$ gives positive norms and never requires dividing by $g_{m,j}$ (so $D = D_c$ and $g = 0$ are legitimately included).
- **All words of external states satisfy H1–H4 (including all-massive words):** Define $A(W)$ for any cyclic word $W$ of $n_\varphi$ scalars and $n_\Phi$ massive states $\Phi_{m_i, j_i}$ as the sum over dissections $(S, J_{\text{int}})$ of the $n$-gon where each massive boundary edge $c_i$ sits on a triangle, no triangle has two edges in $J_{\text{int}} \cup \{c_i\}$, and each $c_i$ contributes the polynomial vertex factor $g_{m_i, j_i}(z_i \cdot k_{R, i})^{j_i}$. Counting $\varphi$- and $\Phi$-half-edges and using the tree Euler relation $V - I = 1$ gives the exact selection rule
  $$n_\varphi = 2 + V_3 + 2 V_4 + 2 I_\Phi \ge 2.$$
  Hence $A(W) \equiv 0$ whenever $n_\varphi \le 1$ — in particular, **every amplitude with only massive external states ($n_\varphi = 0$) vanishes identically**. This satisfies H3 without contradiction: any planar channel cut splits a word with $n_\varphi \le 1$ into two words at least one of which has $\le 1$ external $\varphi$ leg (even when the exchanged particle is $\varphi$), so every residue is $0$. For $n_\varphi \ge 2$, the graph rules factorise cleanly on every level-0 and level-$m$ pole, and reflection reverses each $k_{R, i}$ giving $\prod \eta_i = \prod (-1)^{j_i}$ (H4).
- **Gap (repairable):** The proof never defines $A(W)$ explicitly for words with $\ge 2$ external $\Phi$'s, nor does it prove the $n_\varphi \ge 2$ selection rule or verify H3 for words with $n_\varphi \le 1$ (including all-massive words).
- **Wording flaw in the theorem statement:** Placing *"(and for all words of external states)"* in the main sentence before *"with the joint bound of Theorem 12, and with Regge behaviour..."* reads as if the joint bound and scalar Regge law applied to external-$\Phi$ words as well. They do **not**: e.g., $A(\Phi_{m,j}, \varphi, \varphi, \varphi) = g_{m,j}(z\cdot p_3)^j p(Y_{14}; Y_{35}) + g_{m,j}(-z\cdot p_5)^j p(Y_{35}; Y_{14})$ carries polynomial momentum-polarisation factors $(z\cdot p)^j$ that are unbounded on $\operatorname{Re} Y_X \ge \delta$ and shift the Regge power. (The author acknowledges this under *"What it does not have"*, writing *"Not required and not claimed: ... trajectories for external $\Phi$ legs"*; the theorem statement itself should be worded accordingly.)

*Computer check (`test_combinatorics.py`, Test 3):* Verified exact level-0 and level-$m$ factorisation bijections for all $2^n$ scalar/massive external-state words of lengths $n = 3, 4, 5, 6$ across all internal chords, confirming $0$ graphs whenever $n_\varphi < 2$.

---

## 4. Does the Theorem As Stated Follow? Strongest True Version

- **From the proof as written:** **No**, due to the repairable gaps in (b), (d), (e), (h), (i), (j) and the false Class 3 sub-claim in (h).
- **As a mathematical statement:** **Yes, with one wording fix** (restricting the joint bound and Regge behaviour explicitly to the external-$\varphi$ amplitudes $A_n$).
- **Strongest true version** (proved by the repaired construction):
  > Let $m^2 > -1$, $r \ge 0$, and $D \ge 3$ an integer at which $A_4$ has non-negative partial-wave coefficients $g_{m,j}^2 \ge 0$. Then there exists a system of colour-ordered amplitudes for all cyclic words of external states satisfying H1–H4 (with one positive-norm state $\Phi_{m,j}$ per $g_{m,j}^2 > 0$, all vertices with $\ge 2$ massive states zero, and $A(W) \equiv 0$ whenever $W$ has fewer than two $\varphi$ legs), whose $\varphi\varphi\varphi\varphi$ amplitude is $A_4$, such that the external-$\varphi$ amplitudes $A_n$ satisfy:
  > 1. *Joint bound:* for every $n \ge 4$ and $\delta > 0$, $|A_n(Y)| \le C_{n,\delta}$ whenever $\operatorname{Re} Y_X \ge \delta$ for all chords $X$.
  > 2. *Single-channel weak Regge behaviour:* for every chord $a$, fixed non-crossing variables with $\operatorname{Re} Y_X > 0$, crossing variables $Y_X = \lambda \eta_X$ ($\eta_X > 0$ fixed, $\lambda \to +\infty$), and fixed $Y_a \in \mathbb{C} \setminus \{0, -1, -2, \dots\}$ with $\operatorname{Re} Y_a < 1$, $A_n = \lambda^{-Y_a}(\beta_a(Y, \eta) + o(1))$ with $\beta_a$ finite.
  > 3. *Multi-channel bound:* for compatible chords $a_1, \dots, a_k$ with $0 < \operatorname{Re} Y_{a_i} < 1$, fixed remaining non-crossing variables with $\operatorname{Re} Y_X > 0$, and crossing variables $Y_X = \eta_X \prod_{a_i \text{ crosses } X} \lambda_i$ ($\eta_X > 0$ fixed, $\lambda_i \ge 1$), $A_n = O(\prod_{i=1}^k \lambda_i^{-\operatorname{Re} Y_{a_i}})$ uniformly as $\lambda_1, \dots, \lambda_k \to +\infty$ (even without assuming power-related rates).

---

## 5. Summary of Computer Checks, Reading-Only Checks, and Evaluation of `dressed.py`

### What was checked by independent code (in `independent/review14/`)
- `test_combinatorics.py`:
  - Exact symbolic off-shell $N_m(Y_{b'}; y_1, \dots, y_4)$ over $\mathbb{Q}(m^2, r)$ for $D \in \{3, 4, 5, 10\}$ and levels $m = 1, 2, 3, 4$: on-shell match with $\rho_m$, weight $\le m$, all four quadrilateral symmetries.
  - Exhaustive $(S, J)$ graph enumeration for $n = 4, 5, 6, 7$ (5, 20, 104, 546 graphs): partner non-crossing, $Y_a$-independence for $a \in J$, level-0 and level-$m$ factorisation bijections on all chords.
  - All $2^n$ external scalar/massive words for $n = 3, 4, 5, 6$: $n_\varphi < 2 \implies 0$ graphs, exact level-0 and level-$m$ H3 bijections on all chords.
  - All 180 compatible 2- and 3-channel sets across all graphs for $n = 5, 6, 7$: distinct-factor mapping, partner/diagonal crossing structure, shared crossing chords.
- `test_analytic.py`:
  - $k_8(\xi)$ on the cut plane: boundedness, global bound $|k_8(\xi)| \le |\xi|^{-2}/8!$, flatness at $0$ up to $\arg \xi = \pm 3.141$, smoothness of $k_8(x y^2)$ at $y = \pm i v$.
  - Explicit $C_c^\infty$ bump smoothing operator: polynomial reproduction (incl. $\operatorname{Re} Y = -2$), $O(x^\infty)$ flatness of $\widetilde{k_8}(x; Y)$ and $\widetilde{k_8(x y^2)}(y)$ (incl. $y = 0$ and $\operatorname{Re} < 0$), Method A product $\widetilde{y^2 k_{12}(x y^2)} \to y^2$, and Regge limit $\widetilde{k_8}(\xi/\lambda; \lambda\eta) \to k_8(\xi\eta)$ to $1.5 \times 10^{-16}$.
  - Dressed propagator $p_b$: residue $1$ at $Y_b = 0$, finiteness at $Y_b = -1, -2$, Regge limit at positive/negative/complex $Y_b$, saturation at $\lambda^{-2}$ for $Y_b = 3.5$ (confirming the Class 3 counterexample), and exact factorial growth $\frac{\Gamma(8+4R)}{7! R}(Y')^R$ at $Y_b = -R$.
- `test_E_and_regge.py`:
  - $A_4(Y_s, \lambda)$ asymptotics at $r = 0.7$ and $r = 0$ for 7 complex/negative/positive values of $Y_s$ (including $\operatorname{Re} Y_s = 0$ and $\operatorname{Re} Y_s < 0$), the $\frac{r\log\lambda}{\lambda}$ failure at $Y_s = 1$, and cancellation of both pole and $\log\lambda$ in $E$ at $Y_s = 0, -1$.
  - $T_1(Y_b; \lambda)$ Regge limit under analytic continuation to $\operatorname{Re}(Y_b + 1) < 0$ ($Y_b = -1.5, -1.5 + 0.7i$).
  - Two-channel Regge limit of $S = \{(1,3)\}$ in $A_5$: decay at $Y_{13} = +0.4$ vs blowup $\propto \lambda_2^{+0.5}$ at $Y_{13} = -0.5$.

### What was checked only by reading / hand proof
- Infinite-$m$ convergence of $P_b$ with explicit super-exponential $P_m$ (checked by hand; never summed numerically to $\infty$).
- Combinatorics for general $n \ge 8$ and off-shell $N_m$ for levels $m \ge 5$ (proved by hand for all $n, m$; tested by computer for $n \le 7, m \le 4$).
- Full evaluation of $A_n$ ($n \ge 5$) with all smoothed $p_b, P_b, E$ simultaneously.

### What could not be checked
- Which $(m^2, r, D)$ satisfy four-point unitarity ($g_{m,j}^2 \ge 0$ for all $m \ge 1$), which lies in the parent folder and is taken as a hypothesis of Theorem 14.

### Evaluation of `multiparticle/dressed.py` (read only after independent tests were completed)
`dressed.py` tests substantially less than Theorem 14 claims, though `MULTIPARTICLE.md` is fairly transparent that the analytic estimates of steps 2, 4, and 6 are by hand only:
- `rules()` checks dihedral symmetry, level-0 factorisation, and a level-1 graph-sum identity for $n = 4, 5, 6, 7$ using rational toy functions `p`, `P`, `E` and a symmetric scalar toy `N1(t, s) = 2 + 3t + s` (where `s` is just the sum of the 4 sides, omitting the asymmetric $(y_1 - y_2)(y_3 - y_4)$ off-shell terms and all spin/polarisation structure). It also checks the Class 1 partner property (`if a in nb:`), but does **not** test Class 2, Class 3, multi-channel Regge combinatorics, or external massive state words. Moreover, its level-1 test pre-filters `only=lambda nb, J: a in J`, assuming rather than testing that no other graphs have a pole at $Y_a = -1$.
- `propagator()` tests **unsmoothed** $p(Y; t)$ with $N = 12$ (not $N = 8$ as in Theorem 14 step 3) at only two positive real values $Y = 0.3, 0.8$ (not $\operatorname{Re} Y \le 0$, complex $Y$, or $\operatorname{Re} Y > 2$). It does not test smoothing (step 2), $P_b$ (step 4), $E$ (steps 5–6), or the joint bound.
