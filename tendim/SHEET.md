# Gluons on four-dimensional sheets: a forced 1/y⁴ force, and the space around N sheets

Continues [FORCE.md](FORCE.md). Checks: `python -X utf8 sheet.py` (seconds). By hand; one hostile review ([report](../independent/attack67/REPORT.md)), repairs made. Conventions of FORCE.md; g is now the four-dimensional gluon coupling, tr T^aT^b = ½δ^{ab}.

**In one paragraph.** Put gluons on four-dimensional sheets in ten dimensions. The massless pole of FORCE.md disappears: it is spread over the six directions away from the sheet. Separate the sheets by y instead. The strings between them are heavy, and an ordinary forward sum rule works. (M) The forward coefficient of two gluons on different sheets has a lower bound of the form constant/y⁴, for every y. No other state can weaken it. At distances beyond the string length every finite set of string levels gives an exponentially small part, so the power law comes from the infinite tower. This fits a massless exchange but does not prove one. (N) For one sheet next to N others the same coefficient, with full supermultiplets, is 1 + λα'²/y⁴ in units of its value for a single sheet, λ = g²N. This agrees with the known function H of the geometry around N sheets. The metric itself is not derived.

## Why the pole goes away

For a sheet with d = 4 the open strings carry four-momentum only. The loop has T^{−2} in place of T^{−5}, so the massless closed level gives ∫dw w^{−3} e^{−πwα'P²/2} ∝ P⁴ ln P². This equals the exchange of a massless particle over the six transverse directions, ∫d⁶k/(k² + P²). It is finite at P² = 0, so the divergence used in Theorem I is absent.

## Setting

U(N+1) with one sheet a at distance y from the others. Gluons 1, 2 have the unit-normalised colour E_aa/√2 and gluons 3, 4 E_bb/√2, b on another sheet. Strings from a to b have masses M² = m² + level/α', with

m = y/(2πα').

In field theory m is the mass given by the Higgs mechanism, and y is only a name for the scalar expectation value. E_aa and E_bb commute, so nothing happens at tree level. At order g⁴ the only intermediate pairs are one string ab and one string ba. Take P = 0 exactly (forward scattering), ε₁ = ε₂, ε₃ = ε₄, and ε₁ ⟂ ε₃. The amplitude is an even function A(t).

**Hypotheses.**
- S1. The trees A(1, X, 4, Y), with 1, 4 gluons and X, Y in the bosonic tower stretched from a to b, are those of ten dimensions with transverse momentum ±m along the separation. This is what a sheet (D3-brane) means. It does not follow from the bootstrap.
- S2. Unitarity at order g⁴ with positive norms. Any other states are allowed, but no pair lighter than 2m.
- S3. A(t) is analytic off the cuts, and A = o(t²) at large |t|.

No averaging, no limit P² → 0 and no assumption on singularities (I3) appear. But S3 is an assumption at P = 0 and it is not innocent. In string theory it holds only just: exchange over six open directions gives t²/ln²t. With two or fewer open transverse directions it fails, because a graviton then moves in effectively four dimensions. So S3 excludes four-dimensional gravity from the start. With the bosonic tower alone, S3 is meant for A(t) − A(0).

## Theorem M

*For every y > 0 the forward amplitude is A = A(0) + C(y) t² + O(t⁴) with*

**C(y) > g⁴/(32π²m⁴) = κ²_min/(4π³y⁴), κ²_min = 2π⁵g⁴α'⁴.**

*For y ≫ √α' any finite set of pairs of string levels contributes only O(e^{−cy²/α'}) to C(y), c > 0.*

*Proof of the bound.*
1. By S3, C = (2/π)∫dt Im A(t)/t³ over the cut t ≥ 4m². By unitarity Im A is a sum of squares. So C is at least the contribution C_v of the bosonic tower.
2. C_v comes from the loop of FORCE.md with T^{−2} and a factor e^{−m²T}:
 C_v = g⁴∫dT T³ (4πT)^{−2} e^{−m²T} f_v(T),
 with f_v the share of the bosonic tower in the t² coefficient at fixed loop length. The tachyon term does not depend on t and drops out.
3. The shares of the bosonic tower and of one fermion tower add up to 1. The referee found the closed form of the second. With x = k², Y = (π/2K)² in the closed nome e^{−πw}, T = 2πα'/w,
 f_s = [−1 + 16x − x² + 5(1+x)Y − 4Y²]/(45x), f_v = 1 − f_s.
4. *½ < f_v < 31/45.* Let c = √(1−x). √Y is the arithmetic-geometric mean of 1 and c, so c ≤ Y ≤ (1+c)²/4 ≤ 1 − x/2.
 - f_s < ½ means Q = −1 − 13x/2 − x² + 5(1+x)Y − 4Y² < 0. The maximum over Y is (9/16)(1 − 6x + x²), at Y = 5(1+x)/8. For x ≥ 3 − 2√2 it is ≤ 0, and Q < 0 since at equality the maximum lies outside the range of Y. For smaller x that point lies below c, so Q ≤ Q(c) = −5 − 5x/2 − x² + 5(1+x)c ≤ −7x²/2.
 - f_s > 14/45 means −(1−x)² + 5(1+x)Y − 4Y² > 0. This is concave in Y, equals c(10 − 4c − 5c² − c³) > 0 at Y = c and x(7 − x) > 0 at Y = 1.
5. ∫dT T e^{−m²T} = 1/m⁴ and f_v > ½ give the bound. The second form uses m = y/(2πα') and the exchange of strength κ² over six transverse directions, κ²t²/(4π³y⁴). ∎

*Proof of the last statement.* For any pair of levels the momentum transfers obey −t₁, −t₂ ≥ m². The tree is a polynomial times a Beta function whose arguments are α'|t₁|, α'|t₂| up to integers. It is at most of order B(α'm², α'm²) ~ 2^{−2α'm²}, up to powers. ∎

*Checks.* The closed form agrees with the position averages. 31/45 is the share known from photon-photon scattering. With one boson and one fermion tower κ² = 4π⁵g⁴α'⁴, which for g² = 4πg_s is the literature value ½(2π)⁷g_s²α'⁴. The referee summed the open-string levels at y² = 5.9α' and found agreement to 2 or 3 per cent with a fitted tail. Another fit range was off by 13 per cent.

| y²/α' | 0.04 | 4 | 20 | 79 |
|---|---|---|---|---|
| share of the lightest pair in C (full multiplet) | 1.000 | 0.672 | 0.071 | 1.4e-05 |

*What it means.*
- Neither t² nor 1/y⁴ is evidence for gravity by itself. Every forward amplitude with a gap starts at t². The power 4 follows from dimensional analysis, 1/m⁴, for any charged particle. Yang-Mills theory with a Higgs mechanism has the same law and no gravity.
- The better evidence is the second statement. Beyond the string length each finite set of open strings gives something exponentially small, and yet the sum falls only like a power. One massless closed string gives this directly.
- An earlier version of this note said that on separated sheets a finite number of states is enough. That holds only for y ≪ √α'.
- In content, the bound is standard forward positivity plus the known one-loop coefficient. New are the exact share and its proof.

*Remark (field theory, α'm² ≪ 1).* With the field-theory trees of the W bosons alone, C ≥ (27/40) g⁴/(16π²m⁴). These trees contradict S1 once y is of the order of √α'.

## N sheets and the geometry

**Calculation N.** *Take all four gluons on sheet a (colour E_aa/√2), at distance y from N coincident sheets, with one boson and one fermion tower per colour entry (n = 2). The t² coefficient at order g² and at order g⁴N is* (loops with both edges on sheet a have no factor N and are dropped)

**C = π²α'²g² [1 + λα'²/y⁴], λ = g²N.**

*Derivation.* Tree: the sum over the six orderings of −1/(st)-type terms cancels and leaves π²α'²g²t² in the forward direction (checked numerically). Loop: the integrand is constant, so it is N times the value for a full multiplet, g⁴N/(16π²m⁴) = g⁴Nπ²α'⁴/y⁴. The ratio is λα'²/y⁴. ∎

In the literature the action of a sheet in the space around N others has the coefficient T₃H(y) in front of F⁴, with

H = 1 + R⁴/y⁴, R⁴ = 4πg_sNα'² = λα'².

So one coefficient of the scattering amplitude agrees with H, both the 1 (tree) and the R⁴/y⁴ (loop). In the limit α' → 0 at fixed m the 1 drops out and H = R⁴/y⁴, which in the literature belongs to AdS₅×S⁵ with radius R.

*What this does and does not show.*
- This is a known calculation (Douglas, Kabat, Pouliot, Shenker; Maldacena, "Branes probing black holes"). Nothing in it is new.
- One number per y is matched. That a single function H also controls the motion of the sheet and all higher orders is an assumption of geometry here. For N = 4 supersymmetry the F⁴ term is known to be exact at one loop (Dine, Seiberg).
- Theorem M's positivity does not carry over directly. With all gluons on one sheet the order-g⁴ amplitude has double poles at the string levels, from mass shifts, and the sum rule is not positive term by term.
- It does not derive the duality. That would need all operators and all orders in λ.

## Prior work and rating

[hep-th/9608024](https://arxiv.org/abs/hep-th/9608024) (branes at short distance), [hep-th/9709099](https://arxiv.org/abs/hep-th/9709099) (loop against geometry), [hep-th/9705057](https://arxiv.org/abs/hep-th/9705057) (exactness of F⁴), [hep-th/0602178](https://arxiv.org/abs/hep-th/0602178) (positivity of t² coefficients), [2310.10729](https://arxiv.org/abs/2310.10729) and [2510.19909](https://arxiv.org/abs/2510.19909) (bootstrap on the Coulomb branch). Also close: [2112.12561](https://arxiv.org/abs/2112.12561) and [2503.21864](https://arxiv.org/abs/2503.21864) (known loops kept in positivity bounds), [hep-th/9610174](https://arxiv.org/abs/hep-th/9610174) (one-loop thresholds from BPS states only). Two short searches found no lower bound of the form of Theorem M.

**Rating** (referee): Theorem M 3.5 as repaired, Calculation N 2. The whole chain stays at 5 to 5.5.
