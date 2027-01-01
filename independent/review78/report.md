# Referee Report: `tendim/BOUND.md` (Theorems SS′, TT, UU) and `tendim/bound.py`

Independent verdict formed before reading `attack91`/`attack92` (`attack93` not read).
Scripts: `tendim/bound.py` passes (47.6 s); independent exact script `check_bound.py` passes (43.1 s).
Tags: **(C)** computed exactly, **(A)** argued, **(Q)** literature check.

**Overall verdict.** SS′ and TT are mathematically sound after targeted repairs; no counterexample exists among known 16-supercharge vacua in $d=9..5$, and all five rows of TT's table check out. Theorem UU is **needlessly weak** in $d=8$ because $B_2/C_2/BC_2$ is also excluded at $k=2$, removing $N_V=6$ and $12$. Step 2 of SS′ has a genuine proof gap (reflections alone do not bound divisibility), and TT Step 5 omits coset/origin-shift arguments for $F_4$ and $G_2$.

## Findings (Most Severe First)

### 1. Theorem UU misses excluding $B_2/C_2/BC_2$ at $k=2$ (and has gaps at $k=1$) — High
- **Place:** `BOUND.md` lines 78–89 (Theorem UU statement & Proof step 2–3); `bound.py` lines 102–107.
- **Why it is wrong/incomplete:**
  1. UU says $B_2$ ($A=8B$) "is not excluded here" for $k=2$, keeping $B_2+B_2$ ($N_V=6$) and $B_2+E_8$ ($N_V=12$) in $d=8$. In fact $B_2$ is impossible for $k=2$ too **(C, A)**. Shifting the 2-component origin puts $0\in S_-,S_+$ with $\Lambda_0=\langle S_-\rangle$ of rank $k$. Closure under $n\mapsto 2m-n$ forces $S_-+2\Lambda_0=S_-$, so $S_-/2\Lambda_0\subset\mathbb{F}_2^2$ has $q=3$ (18 non-lattice reflection-closed configs exist at $k=2$!) or $q=4$ (full lattice) cosets. Reflection in $e_1+t$ or $2e_1+m$ maps $S_-$ onto $S_+$, forcing $T_i\subset\frac{1}{2}\Lambda_0$, $P_i\subset\Lambda_0$, $T_i+\Lambda_0=T_i$, $P_i+2\Lambda_0=P_i$. Exhaustive enumeration over all valid $(S_-,S_+,T_i,P_i)$ with $P_i\cap 2T_i=\emptyset$ gives $A/B\in\{1,2,3,4,16..19,32..34,48,49,64\}$ ($q=4$) and $\{4/3,64/3\}$ ($q=3$) — never $8$ **(C)**. Thus $B_2$ requires $k\ge 3$ ($d\le 7$), just like $F_4$ and $G_2$.
  2. Even at $k=1$, step 2 omits why $S_+=S_-$ ($e_1\pm e_2$ are orthogonal, unlike $D_N$ for $N\ge 3$: one needs $0\in S_-,S_+$ plus reflection in $e_1$ or $2e_1$) and omits the $45^\circ$-rotated orientation (where $e_1,e_2$ have single length; self-dual since $A_{\text{rot}}/B_{\text{rot}}=64B/A=8$) **(A, C)**.
  3. Line 81 lists "$N_V>0$" in $d=8$ as a further input, but B4 (a massless charged vector multiplet) already implies $N_V\ge 1$.
- **Repair:** Exclude $B_2$ for $k=2$ (adding the $q=3,4$, $S_+=S_-$, and $45^\circ$ checks). Tighten UU for $d=8$ to $N_V\le 5$ or $N_V\in\{9,10,11,16,17,18\}$; with global parity anomalies ($N_V$ even) and B4 ($N_V\ge 1$), $N_V\in\{2,4,10,16,18\}$ (only $4$ and $16$ remain beyond the known $2,10,18$).

### 2. Theorem SS′ Step 2: reflection invariance does not bound divisibility $m$ — High
- **Place:** `BOUND.md` line 28 ("The norms are bounded, because the reflection in $Q'$ preserves $L$ (step 4): $Q'$ is at most twice a primitive vector of norm at most $2|\det L|$").
- **Why it is wrong:** For $Q'=mP$ ($P\in L$ primitive, $m\in\mathbb{Z}_{\ge 1}$), the reflection $r_{mP}(v)=v-\frac{2(mP\cdot v)}{(mP)^2}(mP)=r_P(v)$ is completely independent of $m$ **(A, C)**. Reflection invariance $r_{Q'}(L)=L$ therefore gives no bound on $m$ and fails to give the uniform norm bound needed for $\varepsilon$ in Step 2. Moreover, for $m=2$, $(Q')^2$ can reach $4|\det L|$ (not $2|\det L|$); if B2 only means integral quadratic form ($v^2\in\mathbb{Z}$, $v\cdot w\in\frac{1}{2}\mathbb{Z}$), the bound uses $|\det(2G)|$.
- **Repair:** Use $SU(2)$ weight integrality on $L$: since physical charges span $L$ (B2) and sit in $SU(2)_{Q'}$ representations, $2(Q'\cdot v)/(Q')^2\in\mathbb{Z}$ for all $v\in L$. Let $d=\gcd(P\cdot L)$ (so $d\mid|\det G|$ for integral bilinear form) and $P^2=cd$ ($c\ge 1$ since $P\in L$). Then $2/(mc)\in\mathbb{Z}\implies mc\mid 2$, giving $m\in\{1,2\}$, $P^2\le 2|\det G|$, and $(Q')^2\le 4|\det G|$ **(A, C)**.

### 3. Theorem TT Step 5: long-root shifts in $F_4,G_2$ are cosets; non-reduced roots omitted — Medium
- **Place:** `BOUND.md` lines 55–66 (TT proof, especially step 5).
- **Why it is incomplete:** After Step 1 chooses lifts with $0\in S_{\text{short}}=\Lambda_s$, $0$ does not automatically lie in the long-root shift sets. In $F_4$, the 24 long roots split into three $W(D_4^{\text{short}})$-orbits ($8_v,8_s,8_c$) with shift sets $P_v,P_s,P_c\subset\Lambda_s/2\Lambda_s\cong\mathbb{F}_2^k$ obeying cyclic $P_v+P_s\subset P_c$. In $G_2$, the positive long roots obey $P_1=P_2=-P_3\subset\mathbb{F}_3^k$ and $P_1+P_1\subset -P_1$. Also TT never explains why doubled roots ($2(e_i\pm e_j)$ or doubled $F_4,G_2,E_8$ roots) are forbidden.
- **Repair:** Show those inclusions force cosets of a single subgroup $H\subset\Lambda_s/r\Lambda_s$ (verified exhaustively for $F_4$ at $k=1,2,3$ and $G_2$ at $k=1,2$ **(C)**), and note residual Wilson-line shifts in $D_4^*/D_4\otimes\Lambda_s$ or $A_2^*/A_2\otimes\Lambda_s$ move $0$ into $S_{\text{long}}$ without disturbing $S_{\text{short}}=\Lambda_s$, preserving density $r^{-j}$ ($0\le j\le k$) and $k\ge 3$. Add Cartan integrality $c_{12}c_{21}=4\cos^2(60^\circ)=1$ to force equal root lengths across every $60^\circ$ pair, excluding doubled roots except on $e_i$ (in $B/C/BC$) and $A_1$.

### 4. Theorem SS′ Step 3: unjustified $1/V$ scaling & narrow `bound.py` checks — Medium
- **Place:** `BOUND.md` lines 31–36; `bound.py` lines 55–107.
- **Why it is incomplete:** Step 3 assumes $\bar{F}\propto 1/V$ without ruling out homogeneous modes growing faster than $1/V$ as $V\to 0$. `bound.py` only tests a 1-variable ($N=1$) isotropic ansatz $fX^2+gXM+hM^2$, samples $P,T$ independently in `closure()` (allowing $P\cap 2T\neq\emptyset$), omits shift-closure checks for $F_4,G_2,B_2$, and tests $E_8$ only on 6 null vectors.
- **Repair:** Exact $\mathfrak{so}(N+k,k)$ parabolic expansion $e^{tP_{i\alpha}}=e^{tN_{i\alpha}}e^{\frac{1}{2}t^2H_\alpha}e^{-tJ_{i\alpha}}+O(t^3)$ yields the full $(x,m)$ directional operator $E_i^{(p)}$ for arbitrary non-isotropic and odd-$m$ degree-4 polynomials **(A, C)**. For $N\ge 2$, the only homogeneous mode is $V^{6/k-1}[M^2+\frac{k+2}{4}x^2M+\frac{k(k+2)}{48}x^4]$ (subleading $O(1)$ or $o(1)$ for $1\le k\le 6$, equal to $(x^2+M)^2$ at $k=6$), so no mode grows faster than or at $1/V$ and all $m$-components vanish at $O(1/V)$ **(C)**. Replace the 1-variable check in `bound.py` and verify $E_8$ across all 1716 degree-6 monomials **(C)**.

### 5. Theorem SS′ B1–B4 & Step 1: minor domain and locus gaps — Low-Medium
- **Place:** `BOUND.md` lines 8–26.
- **Why it is incomplete:** (a) In $d=4$, B4 must assume a *purely electric* massless W boson (or $SL(2)$ S-duality mapping it into $L$, which B1–B2 do not state). (b) Step 1 asserts $q^2=Q^2>0$ without noting why ($Q^2=Q_L^2-Q_R^2=Q_L^2>0$ at $Q_R=0$ since a charged vector multiplet has $Q_L\neq 0$). (c) In $d=9$ ($k=1$), intersections $Z_Q\cap Z_{Q'}$ have real codimension 1 inside $Z_Q=\{Q_R=0\}$, separating it into chambers; openness needs the remark that crossing $Q'_R=0$ at $Q_R=0$ keeps $SU(2)_Q$ unbroken on both sides of the enhanced algebra's Coulomb branch. (d) As acknowledged in "Weak points", finite volume (B1) and the exact $F^4$ PDE (B3, lacking a superspace derivation in $d=8,9$) carry most of the physical weight.
- **Repair:** Clarify electric W boson in $d=4$, add one line each for $Q^2>0$ and $d=9$ wall-crossing.

## Verification of Surviving Results & Counterexample Search

- **SS′ & TT algebra verified (C, A):** W-boson weights $|q_i|^k|q_i|^{2-k}(q\cdot x)^4=q_i^2(q\cdot x)^4=\frac{1}{30}\partial_i^2(q\cdot x)^6$, Meyer threshold $N_V\ge k+4$, finite index from finite volume (Borel–Harish-Chandra), nilmanifold averaging, Lemmas 1–4 ($D_{16}$ and $E_8+E_8$ at $N=16$), TT's $2N+s+2^{6-k}p=32$ with $p+s\le 2^k$ (exhaustively checked on all $3^{2^k}$ disjoint $(P,T)$ configs for $k=1,2$), and exact identities $P_{\text{short}}+\frac{1}{8}P_{\text{long}}=15(x^2)^3$ ($F_4$), $P_{\text{short}}+\frac{1}{27}P_{\text{long}}=15(x^2)^3$ ($G_2$), $P_{E_8}=15(x^2)^3$.
- **TT table audit (all 5 rows correct, C, A):**
  - Heterotic $SO(32)$ ($D_{16}$, $p=s=0$, $d\le 9$): holds.
  - CHL $\mathbb{Z}_2$ / no vector structure ($C_8$, $p=2^{k-2}, s=0$, $d\le 8$): $E_8\oplus U\oplus U(2)^{k-1}\cong D_8\oplus U^2\oplus U(2)^{k-2}$ ($k\ge 2$), $2(8)+2^{6-k}2^{k-2}=32$.
  - CHL $\mathbb{Z}_2$ ($B_8$, $p=0, s=16$, $d\le 6$): $D_8^*(2)$ has discriminant $\mathbb{Z}_2^6$ matching $U(2)^3$ (36 $q=0$, 28 $q=1$, Brown sum $+8$ **(C)**), so $E_8\oplus U\oplus U(2)^{k-1}\cong D_8^*(2)\oplus U^4\oplus U(2)^{k-4}$ starts at $k=4$ ($d=6$). ($B_8$ appears at finite moduli in $d=8,7$, not at a maximal-rank cusp.)
  - CHL $\mathbb{Z}_2$ ($F_4+F_4$, $d\le 7$): $D_4^2$ matches $U(2)^2$ (10 $q=0$, 6 $q=1$ **(C)**), giving $D_4^2\oplus U^3\oplus U(2)^{k-3}$ ($k\ge 3$) with long-root density $1/8$.
  - $\mathbb{Z}_3$ triple ($G_2+G_2$, $d\le 7$): $U^3\oplus A_2^2$ ($k=3$) and $U^3\oplus U(3)\oplus A_2^2$ ($k=4$) have long roots in $3L^*$ of density $1/27$; $A_2^2$ has no isotropic discriminant vectors **(C)**, so $G_2+G_2$ is the unique cusp in 7d.
- **Other 16-supercharge vacua & lattices (no counterexamples, C, A):**
  - $d=9$: $N_V=17$ ($D_{16}, E_8^2$), $N_V=9$ CHL ($E_8$ unique cusp; no norm-4 W bosons in $U\oplus E_8$), $N_V=1$ AEO ($N=0$, no W bosons, $\le 4$).
  - $d=8$: $N_V=18$, $N_V=10$ CHL ($E_8, C_8$ unique cusps since $D_8$ uniquely matches $q_{U(2)}$), two $N_V=2$ theories ($N=0\le 5$).
  - $d=7$: $N_V=19,11,7$ ($\mathbb{Z}_3$), $N_V=5$ ($\mathbb{Z}_4$-triple, $N=2$: $A_1+A_1$ or $B_2$ at $k=3$), $N_V=3$ ($\mathbb{Z}_{5,6}$, AEO, $N=0$).
  - $d=6$: $N_V=20,12,8$ (CHL $\mathbb{Z}_3$ $G_2+G_2$; $\mathbb{Z}_2\times\mathbb{Z}_2$ $U^3\oplus U(2)\oplus D_4\to F_4$ alone, density $1/8$), $N_V=6$ (CHL $\mathbb{Z}_4$), $N_V=4$ (CHL $\mathbb{Z}_{5,6}$), $N_V=0$ (new Type II string islands `2502.19468`, no W bosons). In $d=5$ CHL, $U^5\oplus E_8(2)$ gives norm-4 $E_8$ roots.
  - Reflective/unphysical lattices: $II_{24+k,k}=U^k\oplus\Lambda_{\text{Leech}}$ is avoided because $\Lambda\subset Q^\perp$ forces one of the 23 non-Leech Niemeier cusps, all failing SS′. Unphysical TT/UU solutions ($B_{15}$ at $k=1$ via $U\oplus A_1^{15}$, $B_{14}$ at $k=2$ via $U^2\oplus A_1^{14}$, $A_1+E_8$ via shift covolume ratio $15/8$) exist as reflection-closed lattices, confirming that $F^4$+reflections cannot rule them out alone.

## arXiv Novelty Comparison (Q)

- `1912.06144` (Kim–Tarazi–Vafa): proves $N_V\le 26-d$ via BPS string-probe anomalies, completeness, and distance conjecture (independent inputs from SS′).
- `2008.11729` (Montero–Vafa): gets exact $N_V\equiv 1\pmod 8$ ($d=9$) and $2\pmod 8$ ($d=8$) from cobordism, I-folds, parity, and anomalies — strictly stronger than UU.
- `2104.05724` (Hamada–Vafa) & `2303.13585` (Bedroya–Raman–Tarazi): sharpen 8d (3-brane probes/geometry) and 9d (non-BPS infinite distance/Type I' orientifolds) swampland bounds; neither uses the $F^4$ PDE.
- `2306.07766` (Lao–Minasian): 8d modular anomalies + Borcherds counterterms give reflective lattices ($N_V\le 26$, and $2,10,18$ with full anomaly/decompactification consistency).
- `2605.19002` (Bossard–Lao–Minasian): closest method — protected couplings, cusps, gauge enhancement, duality $\Gamma_0(N)\times\Gamma_0(N)$, and anomaly cancellation isolate $d=8, N_V=2$.
- **Novelty verdict:** The $F^4$ PDE (`1508.07305`, `1608.01660`, `1702.01926`) and 10d Green–Schwarz factorization are known, but deriving the orientifold tadpole equation $2N+s+2^{6-k}p=32$ ($p+s\le 2^k$) and the $d\le 7$ dimension bounds on $F_4,G_2,B_2$ directly from the $d$-dimensional $F^4$ PDE plus Weyl reflections on extended affine root shifts (TT, and its corollary UU) was not found in the literature.

## Honest Ratings (10 Nobel/Turing; 8–9 field-defining; 6–7 strong top-venue; 4–5 solid; 1–3 incremental)

- **SS′ alone:** **5.5/10** (repaired). Clean new route to $N_V\le 26-d$ bypassing probes/anomalies, held back by assuming finite volume (B1) and global $F^4$ PDE (B3).
- **TT alone:** **6.0/10** (repaired). Recovering exact $T^k/\mathbb{Z}_2$ O-plane tadpole cancellation and $d\le 7$ bounds for $F_4,G_2$ (and $B_2$) purely from $F^4$ + reflections is genuinely surprising and strong top-venue material.
- **UU alone:** **4.5/10** as written (**5.0/10** once $B_2$ at $k=2$ is excluded). Nice corollary, but weaker than `2008.11729`.
- **Full chain NN+OO+PP+RR+SS+SS′+TT+UU:** **6.0/10** (repaired). Coherent, self-contained 16-supercharge bootstrap from $F^4$ PDE to gravity, Wilson-line tori, rank bound, and orientifold tadpoles.
- **What would raise the rating (to 7–8):** (1) derive B3 ($F^4$ PDE with W-only poles, especially in $d=8,9$) from low-energy SUSY/unitarity; (2) derive B1 (finite volume) or OO's weak-mixing bound from IR principles, or bound theories with no W bosons; (3) explain from $F^4$/duality why unphysical TT solutions (e.g. $s=2$ at $k=1$, $s=4$ at $k=2$, $p=1$ at $k=3$) fail, or obtain an 8-supercharge analogue.
