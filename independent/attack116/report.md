# Hostile check of eightdim/THEOREM.md

## Fatal errors
None found. The theorem follows from (M),(L),(F),(W),(A) after the repairs below.

## False statement (must be corrected)
Section 4: "a proper subset closed under reflections cannot have density above 1/2" is false.
Take a root w of II_{10,2} and W_w = {r : r^2 = 2, r.w even}. It is closed under its own reflections, proper, and has density
1024/2016 = 32/63, exactly the value forced by the weight (`counterexample.py`, `closed.py`). Removing the class of w gives 1023/2016 > 1/2.
So the weight and reflection closure alone do not exclude II_{10,2}. The proof survives because Step 0 and Step 1 use more:
at every allowed cusp the images must be all 240 roots of E8, which comes from (F). At a cusp orthogonal to w (w in Lambda^perp) W_w has images E7+A1
and violates the F^4 identity. It also violates the squares identity (eigenvalues 18 and 2), so (A) with Section 3 excludes it too.
Correct lemma: W reflection-closed, density > 1/2, and at each cusp the images are empty or all of E8 => W is everything.
The comments in check.py ("closure under reflections is needed") should mention that closure is not enough.

## Repairable gaps
1. Section 1 end, N = 9: "every W charge has norm b or 4b on the A1 line" is false. K at another cusp of the same L can be E8+<b/m^2>.
   Example b = 9/16: v = 3e-6f+8g is primitive and null in U+<b>, and v^perp/v = <1/4> (`cusps.py`).
   Repair: the bound b'^2 <= 1/2 holds at each allowed cusp, so all norms are <= max(2, 2 sqrt 2) and nothing else is needed.
2. Section 3 uses that f(0,l) = 0 for l with a non-zero E8 part unless l is a root, and lists "at most two" extra vectors. Not justified,
   for example (root)+g has norm 2+b, equal to 4b at b = 2/3. Repair: if f(0,l) or f(-1,l) is non-zero, Q = k gamma(l) is in W,
   (norm < 2.83, k = 1), and Q pairs to 1 with some element of L (in E8, or in U for j = 1). Integrality gives 2/Q^2 integral, so Q^2 <= 2.
   Hence l is a root, or l = 0 for j = 1. The extra vectors do not occur and 2w <= 24*5b + 24*(b/6) = 124b < 88 instead of 157.
3. Lemma 1: "comparing two primes" is needed to fix c at odd p for D7, D8. State it: Lemma 8.1(a) changes K only at p, so K'_2 = K_2 and c is 1 (up to a unit that does not matter).
4. The lemma used from paper 2 stands in a section that assumes N = 16, or k = 1 and N = 8. Its part (a) does not need this, but say so.
   Same for Step 0, which applies it to the span M' (use the pair M', Gamma).
5. Wrong numbers: "Lemma 6.1(a)" is Lemma 8.1(a); "Lemma 5.3 (same constant)" is Lemma 5.2; "Theorem 5.1" is Theorem 6.1. Lemma 3.2(a) and Theorem 1.3 are right.
6. Lemma 3: infinitely many k needs nu with nu.r2 != 0 or a2 != 0. True in all uses, add a line. Step 4 needs one combination per prime of v.
7. F has rational coefficients (Phi has n times them): say F = f_Phi/n.

## Hypothesis (A)
- Weight: my index count gives 247 (gravitino) - 1 (dilatino) + l = 246 + l, half of it 124, 128, 132 for l = 2, 10, 18 (`anomaly.py`). Agrees with 2605.19002.
  2306.07766 writes 248 + dim G with rank G = l, which would give 133 for l = 18, against its own 132.
- 2306.07766 says weight 8 for the CHL product. The input E4/(eta(tau)^8 eta(2tau)^8) has constant terms 248 and 8 at the two cusps, so 128 = 124 + 4 is right.
- Simple zero on long and short mirrors: the coefficient of tr R^4 sees only the spin content, so it is the same for both; the regular part then has the weight of l-1 plus 3 vectors. Consistent.
- (A) concerns the tr R^4 function psi only. For l > 2 and kappa = 1 the (tr R^2)^2 function is not holomorphic. For kappa = 0 it would be holomorphic
  of negative weight (l-42)/2 with zeros only, impossible for l > 2 by Koecher. So for N_V > 2 the setting must be kappa = 1. No conflict with (A).
- In 2306.07766 the counterterm is (1/r) arg Psi, so the anomaly alone does not fix the weight. Only weight and unit zero together are a condition.
  (A) also contains "no poles, no other zeros". It is a strong hypothesis but not the answer: II_{10,2} passes the averaged test with 32/63.

## Verified independently
- 248+8 from theta_D8 E4/Delta and theta_D16/Delta (376, 504); 228+10 from theta_D9 E4/Delta and theta_D17/Delta (408, 568) (`forms.py`); 264 and 504 by q-expansion.
- Lemma 2, the table, both identities in Section 3, Eichler orbits, Bruinier Theorem 1.2 and its group (discriminant kernel), rank 1 condition.
- Section 4 steps 0-5 by hand, including local solvability at 2, the cone case (coset representative non-zero at q | vv'), E10 transitivity.
- mod 2: 1500 random closures, only 1023, 1024 above half. mod 3: 24 random closures, none proper above 0.336.
- Corollary: the charge set (norm 2; norm 4 with Q/2 in the dual) is the one stated for the Mikhailov lattice U+U(2)+E8 = U+U+D8 in 2306.07766 and in the CHL literature.

## Overstated
- "derived" status: (F) in d = 8 and (A) for N_V > 2 are assumed. The abstract claim must say conditional.
- Lemma 2 is known: Gritsenko, and Wang 1801.09590 (lemma on weight-0 Jacobi forms), 2301.12606 (identity C = h_j). Cite.

## Literature (arXiv API, INSPIRE citations, web search; 2026-12-31)
- INSPIRE: 2306.07766 has 4 citations (2403.17393, 2501.17228, 2605.19002, one thesis-like entry), 2605.19002 has 1 (2609.10272). By title none covers l > 2 uniqueness; I did not read them.
- No paper found that fixes l = 10, 18 or the set of W charges from the weight (246+l)/2.
- Same physical conclusion with other assumptions: 2110.10157 (string lamppost for d > 6), 2104.05724 (8d, 3-brane probes), 2008.10605. 2611.00235 rebuilds duality frames for 16 supercharges.
- Mathematics: 1801.09590 and 2301.12606 contain the weight identity. When Gamma contains the discriminant kernel and the W set is a full
  union of its orbits, the three cases reduce to short arithmetic: for one root length 2w = 24 + h(24-N) = 248 + N, so N = 16 needs h = 30.
  New here: densities for an arbitrary finite-index Gamma, and Section 4. 2611.16819 gives finiteness of strongly reflective forms for general Gamma, no classification.

## Rating
Correct after repair, conditional. Overall solid. Novelty 4/10.
