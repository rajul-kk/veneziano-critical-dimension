# Referee Report: Theorems NN and OO (`tendim/GAUSS.md`)

Check script: `python -B -X utf8 check.py` (passes in ~35s). Tags: **(C)** computed, **(A)** argued, **(Q)** quoted from opened arXiv sources.

## Verdict Table

|Task|Verdict|Key issue / repair|
|---|---|---|
|1. NN part 1|**Repairable**|$d\ge 6$ mixed-symmetry spin-2 multiplets; tighten G1|
|2. NN part 2|**Repairable**|Constant exact; G3 allows extra charges ($\ge$, not $=$)|
|3. NN parts 3–4|**Repairable** (3) / **Survives** (4)|$m_{\max}$ = max lightest $i$-$j$ W mass|
|4. Theorem OO|**Repairable**|Bound survives; tighten $d=4$ $(S,40S)$, $A_\mu>0$, closure|
|5. 16-SUSY vacua|**Survives**|No counterexamples across six classes|
|6. Novelty|**Novel synthesis**|Ingredients known; Gauss-law, $\kappa_d^2 a V'$, OO new|

## 1. NN Part 1 (Compactness $\implies$ Gravity) — Repairable

Without gravity, no $SO(k)_R$-singlet $\phi_i^2 F_i^2 F_j^2$ supervertex exists at $\mathcal{O}(p^4)$ (**Q** `1503.02077` §4.1; **Q** `hep-th/9903049` (2.11) proves 1D Cartan pluri-harmonicity, giving $\Delta_{\phi_i}F_{iijj}=0$ in $d=4..9$ via Cartan rotation and $T^{d-1}$ reduction, **A**). Neutral vectors lack $\mathcal{O}(p^2)$ or symmetric cubic couplings (4d $\mathcal{N}=4$ little-group weights, **A**); two $F^4$ vertices give $p^6$, neutral loops $p^{d+4}$ (**A**). Positive W-loop charge in $d=4..9$ (**C**) forces a symmetric pole; gravitinos fail by Grassmann parity giving half-integer 3-pt helicity (**A**).

**Gap & repair.** For $d\ge 6$, G1 ("spin $\le 2$") allows exotic mixed-symmetry spin-2 multiplets without a graviton (e.g. 6d $(1,1)$ vacuum $(3,1)$ with $[2,1]$ hook tensor and self-dual 2-forms; $[1^p]$ in $d\ge 7$, **A**). *Repair:* restrict G1 to symmetric spin $\le 2$ (or reduce on $T^{d-4}$ + Weinberg/BBH no-go). Under G4, $\kappa^2\int F_{iijj}/Q_W\sim\kappa^2 D^2/e^2\to 0$ and $d=4$ loop $SV_\phi/Q_W\sim(\kappa^2 D^2/e^2)^3\to 0$ (**A**), forcing $F_{iiii}\neq 0$.

## 2. NN Part 2 ($\kappa_d^2 a=(2\pi)^{5-d}e^6/(2V')$) — Repairable

All factors check independently (**C**): DBI gives $e=T/\sqrt{\tau_p}$, $a=1/\tau_p$, $t_8F^4=E^4\implies F_{iiii}=a/8$, $6F_{iijj}E_i^2E_j^2$; Schwinger proper-time (checked against QED $1/(360\pi^2)$) gives $(6+2\cosh 2x-8\cosh x)x/\sinh x=x^4+\mathcal{O}(x^6)$ and $d=4..9$ flux $4\pi^{5-d}2^{-d}e^{6-k}$. Reducing $R+\frac{1}{8}\mathrm{Tr}(\partial M\partial M^{-1})$ gives $\mathcal{L}_{\mathrm{kin}}=-\frac{1}{2\kappa_d^2}P^2$; with `1702.01926` $G_{\mu\nu}=2P_\mu P_\nu$ (**Q**), $\mathcal{D}=\frac{1}{2}\partial_\theta$, $\theta=\kappa_d\phi$, $4\kappa_d^2\mathcal{D}_i^2=\Delta_{\phi,H^k}$ (**A**). Weight-1 symmetrization of `1702.01926` (2.23) matches (3.21)/(3.27), giving $\Delta_\phi F_{iijj}=\kappa_d^2[a/4+(12-3k)F_{iijj}]$ and $\kappa_d^2 a V'=(2\pi)^{5-d}e^6/2$ (**C**), verified on D-branes on $T^k$ and heterotic $SO(32)$/Type I on $T^k/\mathbb{Z}_2$ (10d integral $16\pi$, **C**; `1702.01926` line 1871 misprints $32\pi$).

**Gap & repair.** G3 permits extra same-sign singularities, giving $\ge$ not $=$ (**A**). *Repair:* assume one minimal-charge $SU(2)$ locus and no other singularities for equality. In $d\ge 5$, $c\delta_{(ab}\delta_{cd)}$ scales as $e^{-4\phi_d/(d-2)}$ vs $e^{2(d-4)\phi_d/(d-2)}$ (`1702.01926` App. B, **Q**), subleading under G4 (**A**).

## 3. NN Parts 3–4 — Repairable (3) / Survives (4)

- **Part 3 (Repairable).** $\kappa_4^2 a\ge 6e^6/(\pi^2 m_{\max}^6)$ and flat Bishop-Gromov hold (**C, A**). *Repair:* define $m_{\max}$ as max lightest **$i$-$j$** W mass (all-sheet min fails for $N$ sheets); $M$ minimal $i$-$j$ loci cancel between Parts 2–3 (**A**).
- **Part 4 (Survives).** Bieberbach cover $\mathbb{R}^m\times T^{k-m}$ has $R^m$ growth (parabolic for $m\le 2$, **A**). Truncating $u_M=\min(F_{iijj},M)$ handles the positive singularity in $d=4..9$ (**A**); forward positivity $\mathcal{M}(s,0)=+4F_{iijj}s^2\ge 0$ (**C**) requires UV completeness.

## 4. Theorem OO — Repairable

On totally geodesic $H^k=O(1,k)/O(k)$ (curvature $-\kappa^2$), $\omega_{ab}\equiv 0$, giving exact $\mu=12-3k$, $\lambda=30-5k$ (**A, C**), verified to $3\times 10^{-8}$ on the 9d $SO(32)$ 1-loop integral (**C**). Steps 1–4, $\eta_0=1/(8(9-k))$, $R_1,R_2$, and $(2j+\sqrt{8k})\sqrt{\eta}/\kappa$ survive (**C, A**). `1702.01926` (4.16) gives $F_{11\alpha\alpha}/(8F_{1111})=\eta_0$ at the $O(p,k)\to O(p-1,k-1)$ cusp for **all** $k=1..5$ with $a>0$ (in $d=4$, $\hat F_{1111}\sim-\ln R<0$ unless shifted by $c>0$, an exact $d=4$ leaf symmetry, **C**).

**Repairs:** (1) *Green's positivity ($k=5,6$):* Step 2 needs $A_\mu>0$, failing in flat space and holding on $H^k$ only because $-\mu<(k-1)^2/4$ ($3<4, 6<6.25$, **C, A**). (2) *$d=4$ loops $(S,40S)$:* matching `1702.01926` (3.31)/(5.43) gives $F^{\mathrm{GAUSS}}=\frac{\kappa_4^4}{8}\hat F^{(p,6)}$, ratio $40$, $S=\frac{3(n_V+2)\kappa_4^6}{64\pi^2}>0$ (**C, Q**). Keeping both $+S$ and $+40S$ adds $SW(R)$ to $\bar F(R)$ with $W=\frac{5}{3}GA_{-6}-\frac{1}{9\kappa^2}(1-A_{-6})$ ($\Delta_{H^6}G=1$, **A, C**). Thus $W(R_2)\ge 0$ for $\eta\le\eta_*=0.031335$ (75% of $(0,1/24)$: **no small-$S$ bound needed**); near $\eta_0=1/24$, $W(R_2)\to -1/(9\kappa^2)$, requiring $S\ll 9\kappa^2(\eta_0-\eta)a$ (stronger than $40S\eta\ll\kappa^2 a$, **C**). (3) *Closure:* by Kazhdan-Margulis (Gauss-Bonnet for $k=2$), no compact $H^k/\Gamma$ ($k\ge 2$) has diameter $\sim\sqrt{\eta}/\kappa\ll 1/\kappa$ (**A**); string position spaces are flat horospheres $T^k/\mathbb{Z}_2$. Phrase OO as a covering-radius bound on $H^k$.

## 5. 16-Supercharge Vacua — Survives

No counterexamples: **$SO(32)$/Type I on $T^k/\mathbb{Z}_2$:** NN1–3 exact; $O^-$ singularities cancel; OO holds on $H^1$ (**C**). **$E_8\times E_8$:** different factors never meet (G3 fails); $a=a_0/\cosh^5(\kappa r)$ (charge $-30a_0/\cosh^7$), $F_{iijj}=-(a/48)\cosh^2(\kappa r)$ solves $H^k$ equations for $k=1..6$ (**C**); same factor has $F_{iijj}=a/24\ge\eta_0 a$ (violates G4, OO) and horosphere charge $3/2\times SO(32)$ (**C**). **CHL $\mathbb{Z}_N$ ($N=2,3,5,7$), reduced rank:** same Ward identity, positive residues $c_k(-1)=+1$ (`1702.01926`, **Q**); $n_V\le 1$ lacks two sheets. **$O^+$ ($O7^+,O6^+,O3^+,\widetilde{O3}^\pm$):** same $i$-$j$ flux; $i$-$i'$ states add positive charge to $a$ (helping OO), zero to $F_{iijj}$ (**A**). **$(2,0)$/LSTs:** 5 and 4 non-compact directions obey NN4 (**A, Q** `1503.02077`, `hep-th/9909219`). **F/M-theory on K3:** exact $G_{p,k}$ Ward identity; curved $\mathbb{P}^1$ violates G2 away from Sen's limit while OO holds on $H^k$ (**A**).

## 6. Novelty (Opened arXiv Sources)

Opened: `1503.02077`, `hep-th/9903049`, `1508.07305`, `1608.01660`, `1702.01926`, `hep-th/0001083`, `hep-th/9909219`, `2104.05724`, `2110.10157`, `2412.03640`, `2506.03253`, `2102.08951`. No-gravity harmonicity (`1503.02077`, `hep-th/9903049`) and supergravity Ward identities (`1508.07305`, `1608.01660`, `1702.01926`) are known (**Q**). Entropy compactness (`2104.05724`, `2110.10157`) covers only $p<d-2$ branes; `2412.03640` studies moduli finiteness; `2506.03253` bounds $R^4/R^2$ hulls via Laplacians; `2102.08951` gives dispersive EFT bounds (**Q**). The Gauss-law compactness$\implies$gravity argument, $\kappa_d^2 a V'$ identity, and hyperbolic-PDE bound for space-filling branes appear novel.

## 7. Ratings

**NN: 5/10** (solid); **OO: 5/10** (solid); **NN+OO: 5.5/10** (upper solid) — exact within 16 supercharges, limited by assumed compactness/G4 (NN) and unmotivated $|F_{iijj}|\le\eta a$ (OO). **Raises rating:** deriving $|F_{iijj}|<\eta_0 a$ from unitarity/causality (**+1.5–2**); an 8-supercharge counterpart excluding `hep-th/9909219` LSTs (**+1–1.5**); deriving $d=8,9$ Ward identities by reduction from $d=7$ (**+0.5**).
