# Uniqueness of open-superstring gluon amplitudes from monodromy: attack report

## Verdict

| Part | n = 4 | n = 5 | n = 6 | n >= 7 |
|---|---|---|---|---|
| (a) B obeys KK/BCJ, basis independent | proved | proved | proved | proved |
| (b) KEY LEMMA | proved | proved, also checked | proved, also checked | proved given the cited determinant or twisted period relation; ranks checked at n = 7 |
| (c) maximal residues are the string's | proved | proved, two computer base cases | **open**: reduced to finitely many levels (all <= 4), not closed | **open** |
| Amplitude unique without a growth condition | **false** (counterexample) | not studied | not studied | not studied |

No counterexample to the residue claim was found. The lemma is true. The proposed argument for (c) has a gap. A different argument, linear in A, closes n = 4 and 5
without using gauge invariance.

Reading of hypothesis (4), measured on the superstring itself (stringdeg.py, exact residues, n = 4 levels 1-3, n = 5 levels up to (3,2)):
- Mandelstam degree across a level-k channel: k+1.
- Degree in ALL crossing products (p.p, eps.p, eps.eps): k+2 on a two-particle channel, **not** k+1. Example: s t (eps1.eps3)(eps2.eps4) in t8F^4 at level 1; a level-1 three-form has three indices.
- A bound of k+1 on all products would exclude the string. An earlier version of this work used it, and its n = 6 "proof" is withdrawn.
- On a three-particle channel I use k+1+min(k,2), from counting oscillator indices. This was not measured.

D is taken large enough that Mandelstams and eps products are independent (no Gram relations). Low D is not covered.

## (a) Proof
F_tau = M F_sigma N^-1, with M the monodromy and N the BCJ change of basis, because the superstring obeys both for generic kinematics.
det F is not identically zero, so A_tau = M A_sigma gives B_tau = F_tau^-1 A_tau = N B_sigma.

## (b) Proof of the KEY LEMMA, all n
Two facts about the basis (a, rho, b, c), with rho running over the permutations of the other n-3 legs:

1. A channel I = {c} + S, with S a non-empty subset of the rho legs, is not planar in any ordering of the basis.
   So F_sigma, and by (2) also A_sigma, is regular there.
2. F_sigma^-1 has poles only at s_J = +K, K >= 1, with J of that same non-planar type. This follows from the determinant

       det F = prod_{I planar in some basis ordering} Gamma(1+s_I)^{m_I} / prod_{I = {c}+S, S non-empty} Gamma(1-s_I)^{m_I},   m_I = (|I|-2)! (n-|I|-2)!

   or from the twisted period relation  F_(b,c)(s) S_0^-1 F_(c,b)(-s)^T = S_alpha'^-1  (S = KLT kernels, S_alpha' entire).

- **s_I = -k, k >= 1.** Choose c in I and a, b outside I (possible since 2 <= |I| <= n-2). F_sigma and A_sigma are regular and F_sigma is invertible at a generic point,
  so B_sigma is regular. B_tau = N B_sigma, and N is singular only at s = 0.
- **s_I = +K, K >= 1.** Choose b in I and a, c outside. I is then planar in the basis, F_sigma is regular and invertible, and A_sigma is regular because there is no
  tachyon. So B is regular.
- **K = 0.** The same choice shows B_sigma is regular at s_I = 0 when I is non-planar in sigma; planar channels give simple massless poles only.
- Generic points of each hyperplane suffice: a meromorphic function with no codimension-one pole is holomorphic. Double poles, multi-particle channels and channels shared by several
  orderings need no separate treatment.

Status of the inputs: the determinant and twisted period relation are standard (Varchenko; Mizera). They were checked here, not re-derived:

| Check | Result | Script |
|---|---|---|
| det F / Gamma product, n = 5 | 1.0 at 4 points | detF.py |
| det F / Gamma product, n = 6 (6x6 Gauss-Jacobi) | 1 to about 1e-13 at 3 points | detF.py |
| twisted period relation, n = 5 | 60 of 60 generic points; the one mismatch, in an earlier 3-point run, has s_123 = 0, where S_0 is singular | detF.py, diag.py |
| residue space allowed by monodromy at s_I = -1,-2,-3 | equals m_I: n=4: 1; n=5: 1; n=6: 2 (pair), 1 (triple); n=7: 6, 2. Zero at a generic s_I | monod.py |
| all-ordering solution space at s_I = +1 | (n-3)! = 1, 2, 6, 24: no jump | monod.py |

Rank of Res F = m_I: the poles are simple and det F has a pole of order m_I, so the rank is at least m_I; the monodromy count gives at most m_I.
Corank: 1 at n = 5; 4 (pair) and 5 (triple) at n = 6.

## (c) What is wrong with the proposed step, and what replaces it
**Gap.** At s_I = -k only Res F . B enters A. The degree bound says nothing about the kernel of Res F (dimension 1 at n = 5, 4 or 5 at n = 6), so "the degree bound removes every
correction, B = A_YM" does not follow channel by channel.

**Replacement.** Let D = A - A_string. It is linear in A and obeys (1), (2) and the string's degree bounds. By induction on n and (3), every *maximal* residue of D with a massless edge
vanishes. (D itself may keep massless poles; only the fully cut residues are used.) Maximal residues R_T are labelled by a cubic tree T with a level on each internal edge.

- *Pairing.* With the other channels cut, monodromy leaves a one-dimensional space (cuts.py, n = 5, 6). As for the four-point string, R_s(a) at t = -d equals +-R_t(d) at s = -a
  whenever u = a + d - H >= 0, H = sum of the four side levels. u = 0 is allowed for D because the maximal residue with that massless u edge vanishes. Same with t and u exchanged.
- *Zero counting.* On an edge at level a, R is a polynomial of degree <= a+1 in t, with zeros at t = -d and u = -d for every flipped tree already known to vanish.
- *Polarisation counting.* At a pairing point the same function obeys the total-degree bounds of both trees, less their known zeros. Two filtrations of a vector space have a common adapted
  basis, so each monomial must fit both budgets. A leg alone in its branch of the quadrilateral has an eps factor costing at least 1 in one of the two; if no placement fits, R = 0 there.

**n = 4, all levels.** N >= 2: 2N zeros against degree N+1. N = 1: zeros t = 0, 1 leave total budget 1 on each side. Every placement of the four eps costs (0,2), (2,0) or more, so R = 0.

**n = 5, all levels.**
- (1,1): linear algebra mod p = 2147483629 with all polarisation structures: 627 unknowns, rank 627.
- a > b, a >= 2: 2a zeros against a+1. a = b >= 3: 2a-1 zeros against a+1.
- (2,2): zeros 0, +-1 on each edge, then linear algebra: 60 unknowns, rank 60.

**n = 6: reduced, not closed.**
- If every residue with all levels <= 4 vanishes, zero counting gives every residue with levels <= 10 (closure.py, cut-off 16; what is left sits at the cut-off, and the cut-off assumes nothing above it).
- The induction on the middle level N then closes by zero counting for N = 5 to 110 except N = 6, which the closure covers (induct6.py). For N > 110 I only have a scaling sketch.
- Assuming only levels <= 3 is not enough for this method: 1924 of 2992 states stay open.
- The finite base is not done. Snowflake (1,1,1) vanishes if zigzag (1,1,1) does (208 unknowns, rank 208). Zigzag (1,1,1) has 16494 unknowns and was not solved.
  Snowflake (2,2,2) has 543280 before gauge invariance is used.
- Components whose Mandelstam degree is <= the level in every channel are easier: counting then needs only the all-ones level (1,1,1) as input.

**n >= 7: open.** Not attempted with the correct bounds.

**Controls.** The string's own n = 5 residues satisfy the degree bounds and the pairing at u >= 1 (four level triples), and the Berends-Giele A_YM used is gauge invariant.
So the string lies in the class, and D does too. I did not fit the string's residue inside the linear system itself.

## Candidates for a counterexample
- **Growth condition is needed.** A_4 = A_string (1 + c sin(pi s) sin(pi t) sin(pi u)) has the same residues at every level, obeys monodromy, has no tachyon, factorises on gluons and is
  gauge invariant. So (1)-(5) do not fix the four-point amplitude. An extension to all n was not constructed.
- **Low-degree polynomial deformation.** B = A_YM (1 + c s t u) raises the level-k Mandelstam degree from k+1 to k+3: excluded by (4).
- **Commutator deformations of 2610.10712**, e.g. [M3, M5] at n = 5: **untested**. Their residue degrees were not computed. They are the best direct test of the n = 5 result.
- **Bosonic string / (DF)^2+YM**: not tested; excluded by its tachyon (2) and F^3 coupling (3).

## Literature
- **arXiv:1602.05522 is a statistics paper.** The intended one is Huang, Schlotterer, Wen, "Universality in string interactions", arXiv:1602.01674. Its abstract conjectures, with checks to seven
  points, universal leading transcendentality, traced to rewriting bosonic disk integrals as superstring ones. That is not a uniqueness theorem. Abstract only read.
- **2212.13998** (Chen, Elvang, Herderschee): field-theory KK/BCJ on one ordering makes monodromy emerge on the other; checked at four points to 36-derivative order. The converse direction. Abstract only.
- **2610.01101** (Cao): closest result. Pairing + integer spectrum + joint degree <= level + Regge decay fix the *scalar* string for all n >= 5. Gluons reach level + 1, so its proof does not
  apply as it stands. Its multi-variable pairing loci are stronger than the one-variable ones used here and are the natural route to n >= 7.
- **2610.10712** (Sung): at fixed Veneziano amplitude and disk monodromy, five-point contacts stay free. So (1), (3), (5) alone are not enough and a massive-level condition such as (4) is essential.
- **2612.00152** (Remmen, Strominger): N-point uniqueness from zeros, monotonicity and exponential softness; different assumptions. Abstract only.
- **2609.29919, 2610.02124, 2609.25025**: four-point uniqueness or constraints from six-point supersymmetric consistency. Abstracts, plus keyword search in the first two.
- **2610.31197**: monodromy at integer loci gives sums over crossed-channel states. Abstract only.
- In these sources I did not find the lemma (b) or a gluon statement with hypotheses (1)-(5). This was not an exhaustive search.

## What remains unproved
1. (c) at n = 6: the finite base (levels <= 4) and explicit bounds for middle level N > 110. (c) for n >= 7.
2. The n = 5 bases are computer results mod one prime. Full rank mod p implies full rank over Q, but the code has had no independent review.
3. The growth condition that turns equal residues into equal amplitudes for n >= 5.
4. The total-degree bound on three-particle channels, and low dimension (Gram relations).
5. The determinant and twisted period relation are cited and checked numerically, not re-derived.

## Scripts (this folder)
detF.py, diag.py: determinant and twisted period relation. monod.py, cuts.py: monodromy ranks. stringdeg.py: the string's degrees and pairing.
closure.py: Mandelstam zero counting. closure3.py: with polarisation counting. base2.py: base cases. induct6.py: n = 6 induction step.

    python base2.py 5 11
    python base2.py 5 22 "1,1"
    python closure3.py 5 14 "1,1;2,2"
    python base2.py 6 snow111 "z1,1,1"
    python closure.py 6 16 1 4
    python induct6.py 110
