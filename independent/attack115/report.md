# Hostile review of multiparticle/ZETA.md

No error found in the proof of Theorem Z. The main problem is novelty: part (c) is already in print, for open and closed strings, with the
same residue-zero argument. Checks: `python -B attack_check.py` (about a minute); `zeta_check.py` passes.

## Findings

### Blocker (for any claim of novelty)

**B1. Part (c) is known in substance and none of the sources is cited for it.**
- Open: Wan, Zhou, 2605.11084. Splitting gives ln B = F(s)+F(t)-F(s+t), then a product over an unknown spectrum. Finite spin and positivity at
  the first massive pole mean no zeros at t>0, so s_n - s_1 is in the spectrum and s_n = n s_1. An appendix weakens the assumptions on the rest of the spectrum.
- Closed: Huang, Wan, Wang, Zhou, 2610.02124, Sec. "Finite-spin support and Virasoro-Shapiro uniqueness": same exponential form,
  g(s)g(t)g(u) product, polynomial positive residue at the lowest level only, result s_n = n s_1 and coefficients zeta(2k+3).
  Also 2606.19283 (H5, eq. sigma_n - sigma_1 in {sigma_m}, then alpha_{2k+1} ~ zeta(2k+1)) and Berman et al. 2607.14230, Sec. 6.4.
What ZETA.md changes: it replaces the dispersion relation / positive measure by meromorphy and finite order (arbitrary complex c_k). That is a
variant of hypotheses, not a new conclusion. The slogans "positivity at one level selects the string and the true zeta values" cannot be presented as new.
Repair: cite these four in Sec. 1 and at (c); state (c) as "the known conclusion without dispersive input"; lead with (a) and (b).

### Should

**S1. Remark 2 is wrong as worded.** "Spectrum, spins and Regge behaviour do not suffice without positivity" contradicts part (b): if the
spectrum is gN, then (M),(S),(O) already give the string, with no positivity. The examples have a different spectrum (missing levels).
Repair: "finite spin, the string's spin at every occurring level, and Regge behaviour do not suffice; the missing levels are excluded by
positivity or by giving the spectrum". For the Regge factor write "independent of s, dependent on t": prod (gn+t)/(gn).

**S2. The exponential form carries the result; the summary does not say so.** Counterexample outside the form: F = [V_1(s,t) + V_{sqrt2}(s,t)]/2,
the mean of two strings with level spacings 1 and sqrt2. It obeys (M), (S), (O), has the correct massless residue, and is positive at every level for D<=10,
because each residue is a positive multiple of a string residue (known no-ghost result; checked here at seven levels in D=4), yet T = N u sqrt2 N is neither a semigroup nor commensurable, and the c_k change. The same works for
closed strings. So "finite spin forces the masses to form a semigroup" and "positivity selects the string" are false without the form.
Bespoke amplitudes (2308.03833) are another published class with polynomial residues and tunable masses outside the form (abstract read only). A closed triple product with finite
spin and missing levels is eq. VirasoroGen of 2210.12163, Gamma(-s)Gamma(-t)Gamma(-u)/(stu Gamma(s-alpha)Gamma(t-alpha)Gamma(u-alpha)): levels 1..alpha are absent and g(x)g(-x) is not 1. For a triple product, oddness of log g is
exactly the correct massless residue. Repair: put "within the exponential form" in every slogan and give this example in Remark 1.

**S3. The closed form is no longer just an ansatz.** ZETA.md calls it only "the low-energy form in which odd zeta values occur". It is now derived in
N=8 supergravity with SU(4)xSU(4) and scalar parity at six points: evidence through O(s^13) in 2607.14230, all orders in 2610.02124. Cite; this strengthens the result.

**S4. (c) uses more than it needs.** (S) at M alone suffices. Then T+M is in T, the zeros at M level are at t = M-a (closed also t = a), positivity excludes every
a != M, and each class mod M has its least element among the a's, so T = MN. Also k(t)-k(t-M) constant gives the M-periodic statement, and (O) ends the
proof. The literature already assumes finite spin only at the first level, so the present (c) is in this respect weaker than what is known.
Without positivity, (S) at M alone does not give a semigroup: T = N u (N+sqrt2) has level-1 residue t(t+sqrt2) up to a constant. So (a) really needs (S) at all levels.

**S5. (P1) is right but not justified.** It is imposed on the residue with the prefactor removed; unitarity is about the full one. The step is
fine for this reason: for states 1,2 with the same polarisation e (e.e=0) and 3,4 with its conjugate, the prefactor is a constant times s^2 (closed: s^4),
which is constant on the pole. In D=4 (helicity --, ++) this gives a Legendre sum. In D>=5 choose e orthogonal to the scattering plane. Then
Cauchy-Schwarz for the factorised residue gives |r(x)| <= r(1), all that (c) uses. Repair: add two lines, and perhaps weaken (P1) to |r(x)| <= |r(1)|.

**S6. Hadamard step is too quick.** "1/F_T is of finite order on suitable circles" - but (O) supplies its own circles r_j, which may pass at or near the poles of
1/F_T (the lines s+t = -m). Repair: E(s) = F(s,t)/(G_T(s)G_T(t)) = e^{L}/G_T(s+t) is entire in s, and 1/G_T is entire of order 1,
so |E| <= exp(r^N') on |s| = r_j, hence T(r_j, e^L) <= T(r_j,E)+T(r_j,G_T(.+t)) = O(r_j^N''). As e^L is entire and zero-free,
Borel-Caratheodory on r_j/2 along the sequence makes L a polynomial. Closed: use 1/(g_T(s)g_T(u)) the same way, clearing its poles with an entire
denominator of order 1.

**S7. Published statements that (a) corrects, not mentioned.** This is the best selling point of the note.
- 2607.14230 says polynomiality of the first residue ALONE makes the spectrum exactly linear in the product form. As written that is false: {2,3,4,...}
  has polynomial residues at all levels. Positivity is needed (2610.02124 adds that step).
- 2210.12163, after the Coon-like solution, says that a product over "an arbitrary subset of the integers", unlike a shifted sequence, has non-polynomial residues. True for a generic subset,
  but every cofinite additive subset is an exception, e.g. {2,4,5,6,...}. The shifted case {a,a+1,...} is already theirs, see Novelty.
- 2210.14920 finds only the string spectrum for generalised Virasoro, because it assumes the truncation rule N_{N+n}(lambda_N, lambda_n)=0, i.e. index addition. The
  semigroup amplitudes avoid it by shifting the index (its footnote mentions the more general rule). No contradiction, but it must be explained.

### Nits

- N1. State the formula c_k = sum_{m in T} m^{-k} (k>=2 open, odd k>=3 closed); verified to 1e-30. It answers the title's question directly: the admissible numbers are
  the zeta functions of numerical semigroups.
- N2. With string monodromy in the open case, c_{2j} = g_0^{-2j} zeta(2j) already fixes T by N1, so (c) needs no positivity there. Worth a remark (cf. 2605.11084, monodromy proof).
- N3. Say whether (S) means the residue of F or of A (equivalent, since the zero at t=0 is automatic), and that nu is the order along s=s_0 at generic t.
- N4. The freedom without (O) is modulo linear terms; say p has its linear Taylor term removed. In (b), "one to one" is for F.
- N5. Sec. 4, Sung's families: they carry a real parameter rho and allow rho <= 0 (formal continuation of the monodromy). Theorem 1.2 needs alpha' > 0, so the corollary covers
  rho > 0 only. Also Sung's question concerns factorisation on a massive spectrum and does not assume (G); "a partial answer, under (G)" is accurate.
- N6. Multiple zeta values: the argument is sound (convergent form, no boundary poles, regular at s=0, lowest-degree comparison). But that the disk matrices give and
  generate multiple zeta values is standard (Terasoma; Brown; Broedel-Schlotterer-Stieberger-Terasoma via the Drinfeld associator). Cite and call it a remark.

## Checked and survived

- Global form: single-valuedness kills residues of H'', simple poles of H' with integer residues, G and g meromorphic; no monodromy loophole.
- Divisors and signs, open and closed; mirror poles t = m+m'; double zeros (a + a' = m gives order two in both the residue and the product); a = m cancels 1/t and 1/(tu).
- Semigroup, finiteness, commensurability, count m/g - 1; tested on six semigroups by zeta_check.py. The entire factor must be constant.
- F_T: rational residues, polynomial after pole cancellation, finite order, exponential form with odd k only; linear terms cancel because s+t+u = 0.
- g-periodicity from k(t)-k(t-m) constant for all m in T (g is an integer combination); additive + periodic + analytic gives 0.
- Sign and normalisation in (c), D = 3 included; strict violation at x=-1 (open) and x=0 (closed). For {2,3}, {3,4,5}, {2,5} positivity also failed at each of the three lowest levels (D=4).
- Remark 1: zeta(3) factor exp(delta n^3(1-x^2)/4) and its positivity for delta<0; delta_k; limsup >= 2 pi/g (exponential type of a non-constant periodic entire function);
  a finite change is a polynomial and so is excluded.

## Novelty

Searched arXiv (product amplitudes, satellites, bespoke, uniqueness of Virasoro-Shapiro, semigroups) and read the relevant parts of 2203.00696, 2210.12163, 2210.14920, 2207.08855,
2508.09246, 2605.11084, 2606.19283, 2607.14230, 2607.27300, 2609.29919, 2610.02124 and 2610.10712.
- (a): partly known. For T = {a, a+1, ...} (the "ordinary" semigroups, including Remark 1's string without its first level) the open F is
  Gamma(a+s)Gamma(a+t)/(Gamma(a)Gamma(a+s+t)). In their sign of s this is the q -> 1 amplitude of 2210.12163, eq. almostVeneziano, at delta = alpha = a (checked numerically). There it is a scalar amplitude without
  the massless pole 1/(st). Must be cited. Not found, and apparently new: general semigroups, necessity of closure under addition, the Apery formula, completeness. Short to prove once the known product form is there.
- (b): the product over a spectrum is known; the finite-product form, the periodic-function ambiguity and the removal of dispersion relations by finite order appear new.
- (c): known (B1), up to hypotheses.
- Corollaries: the one on Sung's families is a direct application of the gluon paper; the one on multiple zeta values is essentially known.
Limits: 2308.03833, 2406.04410, 2312.07652, 2310.12207 and 2302.12263 by abstract only; title/abstract search otherwise; older dual-model papers (1968-75) not read.

## Scores

**Overall 4/10** (correct, neat, short; good as a section or short note after S1-S7). **Novelty 3/10** ((a),(b) small but real, with one family known; the headline (c) is already published).
