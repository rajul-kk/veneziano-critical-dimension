# Correctness review: Section "Consequences at one loop in four dimensions" and paper2 remark 4

**Verdict.** No computational error. All numbers, exponents, signs in the proofs and the eleven new bibliography entries check out. One sentence elsewhere in the paper is now false (F1), and four statements in the section say more than their assumptions or proofs give (F2-F5). The rest is wording. paper2 remark 4 is correct. No withdrawn closed-string mass bound reappears.

Line numbers refer to `paper/main.tex` unless stated. No reviewed file was edited.

## Findings

| # | Severity | Exact quote | Evidence | Smallest replacement |
|---|---|---|---|---|
| F1 | wrong | l. 526: "This is the only statement about gravity in this paper, and it does not derive the graviton." | Section sec:loop now has statements about the graviton, G_N, M_Pl and closed strings. | "This is the only statement about gravity that follows from the two theorems, and it does not derive the graviton; Section~\ref{sec:loop} assumes the closed channel." |
| F2 | overclaim | "Both assumptions hold for D-branes with four flat directions and any compact unitary internal theory with chiral projection and without closed tachyons." | The internal theory must be N=1 superconformal with c=9: Z_0, B_j>=0 and spin two rest on it. THEOREM.md (class W) says so and also excludes strong coupling, strong warping, Ramond-Ramond flux and heterotic strings, and ignores tadpoles. | "Both assumptions hold, at leading order in the string coupling and with tadpoles ignored, for D-branes with four flat directions and any compact unitary $\mathcal N=1$ superconformal internal theory with $c=9$, chiral projection, no closed tachyons and no Ramond--Ramond flux." |
| F3 | overclaim | "If its square is included in $\kappa_j^2$, the same proof, with $0.498$ in place of $\tfrac12$, gives $c=0.0020$." | The proof used "factors at most one". Now one needs w(h) <= F(h)^2, where w(h)=(1-h/0.498)e^{-2 pi h/t} and F=Gamma(1-4h)/Gamma(1-2h)^2. This is a separate inequality, proved in THEOREM.md (log-convexity, three ranges) and nowhere in the paper. F also has a pole at h=1/4. The number is right (0.002006 at t=1/2, 0.002004 at t=0.502; max w/F^2 = 1, at h=0). | "... gives $c=0.0020$: one also needs $(1-h/0.498)e^{-4\pi h}\le\bigl(\Gamma(1-4h)/\Gamma(1-2h)^2\bigr)^2$ for $0\le h<0.498$, which follows from the log-convexity of $\Gamma$ (at $h=\tfrac14$ the left side of \eqref{eq:spintwo} is infinite). Here $t=\tfrac12$." Better: add the four lines of the THEOREM.md argument. |
| F4 | overclaim | "Assume Regge behaviour of the loop. Then, whatever open strings there are besides the tower, ..." (Prop. reach) | The proof also uses: order g^4; disjoint colours (SU(N), N>=4); unitarity with intermediate states of positive norm; gluon trees unchanged; the tower running in the loop (assumption (a)). "Further strings only add" is false without positivity. EXCHANGE.md and TRAJECTORY.md state these. | "Assume \textup{(a)}, with intermediate states of positive norm and the gluon trees unchanged, and Regge behaviour of the loop. Then, at order $g^4$, for the gluons above, whatever ..." |
| F5 | overclaim | "So gluons without a common colour must exchange something that grows faster with energy, and reaches further, than any exchange of open strings." | It is conditional (Prop. reach). In (i) it is a part of a unitarity sum, not an amplitude (the full forward sum is infinite; EXCHANGE.md says exactly this). "Reaches further" holds only in the sense of exceeding s^1 up to b = (sqrt3/2) sqrt(alpha') ln s; an open trajectory 1+alpha'T has s^{1-xi^2/4}, positive up to larger xi than 11/8-xi^2/2. | "So, under these assumptions, the absorption of gluons without a common colour grows faster than any exchange of open strings allows, out to impact parameters $\sqrt{3\alpha'}/2\,\ln s$." |
| U1 | unclear | "Let $T$ be the square of the momentum transferred between the pairs." | With the metric of Section 2 (mostly plus, pole at s_I=-M^2) the square of p_1+p_2 is s_12, and the pole is at s_12=-m^2. The formulas (alpha(T)=2 at alpha'T=5/4; open trajectory 1+alpha'T) need T=-s_12. Likewise s=-(p_1+p_3)^2. | "Let $T=-s_{12}$, so that an exchange of mass $m$ is a pole at $T=m^2$." and "Let $s=-s_{13}$ be the square of the energy". |
| U2 | unclear | "Every further tower of open strings has four flat directions and an internal weight $h\ge0$ of its lowest state, so that there are no open tachyons." and "Let $h$ run over the internal weights of all bosonic towers in the loop" | (1) "Internal weight of a tower" is not defined; THEOREM.md's convention (lightest state a vector of mass^2 h/alpha' or a scalar of mass^2 (h-1/2)/alpha') was dropped. So h>=0 does not by itself exclude tachyons (a scalar tower needs h>=1/2). (2) The gluon tower contributes all states of V to Z, so it is many weights, not one. | "... four flat directions and lowest internal weight $h\ge0$: its lightest state is a vector of mass$^2$ $h/\alpha'$, or a scalar of mass$^2$ $(h-\frac12)/\alpha'\ge0$." and "Let $h$ run over the weights of the internal states of all bosonic towers (for the gluon tower, the states of $\mathcal V$)". |
| U3 | unclear | "the imaginary part $\operatorname{Im}\tilde A(s,b)$" and (ii) "grows at least like $s^{11/8-\xi^2/2}$" | Ã is not defined (normalisation decides 11/8 or 3/8). In D=4 the b-transform of the full loop is infrared divergent too (the forward Im A behaves like ln q^2/q^2), which the paper mentions only for (i). TRAJECTORY.md: the divergence is of order s ln^2 and does not affect exponents above 1. | "$\tilde A(s,b)=\int\frac{d^2q}{(2\pi)^2}e^{iq\cdot b}A(s,T=-q^2)$, with an infrared cut-off on the massless exchange, which adds only order $s$ up to logarithms." |
| U4 | unclear | "In the closed channel the character of $\mathcal V$ without fermion sign becomes a continuum, because" | \eqref{eq:continuum} is not the character. One step is missing: Z_0 = e^{5 pi t/8}(1-e^{-pi t}) sqrt(theta_3/eta)/eta, and the last factor is self-dual up to sqrt t (checked numerically). | "..., because $Z_0=e^{5\pi t/8}(1-e^{-\pi t})\sqrt{\theta_3/\eta}/\eta$, with $\theta_3,\eta$ at $it$, and" |
| U5 | minor | "In particular the tower alone gives a continuum that starts at $\frac{\sqrt5}2M_s$ and no graviton." | True for closed-channel spin two. The tower alone also has a scalar tachyon trajectory and open-string singularities from T=0 (EXCHANGE.md). | "In particular the closed spin-two exchange made by the tower alone is a continuum that starts at $\frac{\sqrt5}2M_s$, with no graviton." |
| U6 | minor | "Let $F_n(s)$ be the forward sum over pairs with weight $(k^2)^n$." | F_n is the matrix of disk integrals throughout, including the first paragraph of this section. Also kappa is the monodromy constant of Thm. phases and here the gravitational coupling; lambda is also a spinor. | Rename F_n to I_n (formula and proof of (i)). |
| U7 | minor | "The coupling of the leading closed state to two gluons has its first pole at $\alpha'T=\frac34$ ... The saddle lies below it." | The continuum levels p>0 have poles at 3/4-2p^2, some below the saddle. TRAJECTORY/attack120: the crossed poles give less than s^1, so (ii) stands. | Add: "Levels of the continuum whose pole lies below the saddle add less than $s$." |
| M1 | minor | l. 1003: "the exponent in Proposition~\ref{prop:reach}(ii) for the cut with its coupling to gluons" | `reach.py` tests D=4 only at xi = .2, .4, .6, .7 (not up to sqrt3/2) and keeps only levels whose pole lies beyond the saddle. | "..., for $\xi\le0.7$ and the levels whose pole lies beyond the saddle." |
| M2 | minor | "the conditions on a lowest state up to weight $5$ in $\mathcal V$ have the gluon as their only solution" | `generate.py` also restricts the fermion charge to q<=4. | "... up to weight $5$ and charge $4$ ..." |
| M3 | minor | "We know their paper from its abstract only." | Accurate per the notes, but unusual in print. | Read the paper before submission, then delete the sentence. |
| P1 | minor (paper2 remark 4) | "The CHL strings and the string islands with the groups $\Gamma_0(N)$ agree with it" | What is checked is that every cusp charge is 0 or 1/q' for an integer q'. Nothing checks that q' is the axion shift q of a light critical string there, and the island functions are conjectured (remark 1). | "... are consistent with it: the charges at all their cusps have this form, being $0,\frac16,\ldots$ or $1$." |

## Verified by computation

Own scripts (mpmath, scratch folder):

- Character of H: 2, 7, 24, 68, 182 (next 441).
- Right side of the spintwo inequality: h*=1/2, t=0.502 gives 0.0021165 (0.0021 is rounded down). h*=0.498 gives 0.0020057 (t=0.5), 0.0020037 (t=0.502). t_max = 0.5774 and 0.5727.
- max w/F^2 = 1.0 (at h=0) on 20000 points, both t.
- M_s threshold: 1.231e16 GeV (c=0.0021, alpha=0.022, reduced M_Pl 2.435e18).
- eq:continuum: ratio 1 at t = 0.3, 1, 2.5. Z_0 factorisation of U4: ratio 1 at t = 0.4, 1.3.

Project scripts, run read-only:

- `tower.py`: 2,7,24,68; c=0.002117; c'=0.002006. `check.py`: smallest torus sum 4.30 against 0.0022. `torus.py`: open/closed identity and kappa^2 normalisation pass. `spin2.py 7 1e-7`: 0.004378.
- `exchange.py`: transform assertions pass for D=4..9. `reach.py`: D=4 exponents agree with 11/8-c^2/2 to 0.0001-0.0004. `generate.py`: only solution is the gluon.
- `attack119/irrep.txt` (stored output, script read, not rerun): span from the gluon is 2,7,24,68,182, as the paper says.
- `fourdim/charges.py`: 64 shapes (42 CHL + 22 islands); charges 0, 1/6, 1/4, 1/3, 1/2, 1; none outside {0, 1/q}.
- `main.pdf` contains the section and no "??".

References checked on Crossref / arXiv (by DOI or id only): Brower, Brower-Friedman, Del Giudice-Di Vecchia-Fubini, Dudas-Mourad, Friedan-Konechny-Schmidt-Colinet, Lovelace, Danilov-Lipatov, Thorn, Rojas-Thorn, Banerjee-Eberhardt-Mizera (SciPost Phys. 19, 052 (2025)), Goddard-Rebbi-Thorn (Nuovo Cim. A 12, 425 (1972)). Title, authors, journal, volume, first page and year all agree.

## Derived by hand (correct)

- Lowest-state cases q = 0, 1, 2, >=3, including the norm (c/3)(r^2-1/4) = 6 and the q=0 superprimary argument.
- Prop. spintwo: multiplier e^{pi/4t}, closed derivative 2 pi (h-1/2)/t^2, open logarithmic derivative, t^2<=1/3, direction of the inequality, factor (1-2h)e^{-2 pi h/t}<=1, kappa_j^2 = alpha' g^4 B_j/2 pi matching the right side, m_j<sqrt2 M_s as h<1/2, the either-or.
- rho ~ 4 pi^2 p^2 (positive, quadratic at threshold), m^2 = 5/4+2p^2, alpha(T).
- Saddle alpha'T=xi^2, exponent 11/8-xi^2/2, above 1 iff xi<sqrt3/2; alpha(3/4) = 7/4 = 1+3/4; coupling pole at T = 2-m^2.
- F_n = C n! lambda^n; means 3 lambda and 12 lambda^2; Paley-Zygmund 1/4 x 9/12 = 3/16; Cauchy-Schwarz (3F_2/16)^2/F_4; finiteness for n>=2.
- paper2: inflow n q p_1/2 = (c_L-c_R) p_1/24 gives c_L-c_R = 12 n q; heterotic (24,12) with n=1, q=1 agrees; type II (12,12) gives 0.

## Read only, not verified

- The light-cone form of H, the commutator [A,J] and the double-residue step (checked numerically in attack119).
- Dudas-Mourad's form factor, the Lovelace / Thorn / Danilov-Lipatov attributions (content), Goddard-Rebbi-Thorn's content.
- Regge behaviour of the loop (an assumption; untested, as the paper says).

## Consistency

The plan of the paper and the Lean sentence are accurate. "Unitarity is not used beyond factorisation on massless poles" is scoped to the main theorems and stays true. The only contradiction found is F1. Neither withdrawn bound (1.118 M_s, 1.155 M_s) is claimed; the section's last sentences match the notes.
