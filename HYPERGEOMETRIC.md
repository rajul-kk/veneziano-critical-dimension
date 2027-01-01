# The hypergeometric family: positivity at every level is decided by levels 1 to 12

Amplitude (arXiv:2409.09561, a = 1): A(s,t) = 1/(m²−s) · 3F2(1, m²−s, 1+t+r−m²; 1+m²−s, 1+r; 1), poles at s = m²+n with residue
R_n(t) ∝ (1+t+r−m²)_n / (1+r)_n. r = 0 is the Veneziano amplitude. "Positive in D" means that every Gegenbauer coefficient of every
residue is ≥ 0. Four-point statement only.

**Theorem (computer-assisted).** Let −1 ≤ m² ≤ 1/3, r > −1, g = 1+m²+2r.

1. If g < 0, the amplitude is not positive in any D.
2. If 0 ≤ g ≤ 2, that is −(1+m²)/2 ≤ r ≤ (1−m²)/2, and D ≥ 3, the amplitude is positive in D if and only if its levels 1 to 12
   are. So D_c(m², r), where it is ≥ 3, is fixed by finitely many explicit polynomials in D.
3. On two lines D_c is explicit, wherever it is ≥ 3:
   - g = 0: D_c = 1 + (2−3m²)², for −1 ≤ m² ≤ (2−√2)/3 ≈ 0.195
   - g = 1: D_c = 1 + 9(1−m²)², for −2/3 ≤ m² ≤ 1/3

The g = 0 line contains the bosonic string (m² = −1, r = 0: 26), the type-I value (m² = r = −1/3: 10) and the "critical" amplitude
of arXiv:2409.09561 (m² = 0, r = −1/2: 5). The g = 1 line contains Veneziano at m² = 0 (10).

![Critical dimension over the family](family_map.png)

## Proof

Notation as in [PROOF.md](PROOF.md): d = D−1, c = n+1, κ = n−3m², w = 2j+d−1, k = n−j = 2P+ε.

1. With t = κ(x−1)/2 the i-th factor of the residue is κx/2 + g/2 + i − (n+1)/2, so steps 1 to 4 of PROOF.md hold word for word with g
   and κ independent; (1+r)_n > 0. The recurrence depends on m² only through s = κ−c = −1−3m². r enters only through
   G_u = g^{2u}/(2u+ε)!, so E_R = Σ_u g^{2u} W_u with W_u free of r.
2. Part 1: the coefficient (n, n−1) is a positive number times g.
3. The rectangle −1 ≤ m² ≤ 1/3, 0 ≤ g ≤ 2 is cut into boxes. In some, one coefficient of level ≤ 12 is certified < 0 at D = 3 on the
   whole box: there the amplitude is not positive in any D ≥ 3 and nothing is left to show. (Near m² = 1/3, g = 0 D_c falls to 2, where
   infinitely many coefficients vanish together, so no finite list of levels would do below D = 3.) In each other box
   d is a rational linear function of m² for which exact Bernstein certificates in (m², g²) show:
   - (a) one coefficient of level ≤ 12 is < 0 on the whole box, so levels 1 to 12 are positive only for D < d+1;
   - (b) every coefficient with P ≥ q is ≥ 0 (bulk and strip, width q);
   - (c) for P < q, every coefficient of level > 12 is ≥ 0: for each k, a polynomial in j with nonnegative coefficients from some j0 on,
     and the finitely many smaller j one by one.
4. So at D = d+1 every level > 12 is ≥ 0, and by the positive connection formula for normalised Gegenbauer polynomials (index ≥ 0,
   D ≥ 3) also at every lower D ≥ 3. If levels 1 to 12 are positive in D, then D < d+1 by (a), so all levels are. The converse is trivial.
5. Part 3: at the stated D, levels 1 to 12 are certified ≥ 0 along the line. (2,0) at g = 0 and (3,0) at g = 1 are positive multiples of
   (2−3m²)²/d − 1 and (3−3m²)²/d − 1, zero there and negative above. ∎

Run (`hyper.py`):

| Command | Result |
|---|---|
| `cover 2` (41 min, 0.74 GB) | 800 of 800 cells certified, 978 boxes, 0 failed, widest strip 11; 12 cells settled entirely by a level ≤ 12 being negative at D = 3 |
| `lines` | levels 1 to 12 certified on both curves; (5,0) on g = 1 is 2/3 (3m²−4)(3m²−2)(3m²+1)² ≥ 0 |
| `check` | 300 exact points: the strip and trajectory polynomials equal direct elimination and the product form; 40 random boxes: the Bernstein, exceptions and negativity steps agree with direct values; 51,600 direct coefficients ≥ 0 just below D_c (levels ≤ 40); raising D by 4 breaks all four test boxes |

Status: computer-assisted, relies on python-flint, not independently checked.

## What the map shows (numerical, not part of the theorem)

- **A scalar does not always set the bound.** At m² = −1, r = 0 a scalar (2,0) and a vector (3,1) vanish together at D = 26; for small
  r > 0 the vector goes negative first. At g = 2 it is (8,3), and continuing to r = 2 it is (15,8) at D ≈ 67 (levels ≤ 22).
  For D this large, the low-spin dominance proposed in arXiv:2403.00906 needs a cutoff that grows with r.
- **r > 0 raises the four-point bound.** At m² = −1, D_c grows from 26 at r = 0 to about 45.5 at r = 1.

## Known and new

| Piece | Source |
|---|---|
| the family, numerical D_c, part 1, positivity in part of the region | arXiv:2302.12263 (Fig. 1), arXiv:2409.09561 (which calls its proven region "quite far off" the numerics) |
| (m², r) = (0, −1/2), D ≤ 5 | arXiv:2502.20372 |
| m² = −1, r = 0, D ≤ 26 at all levels, and the method | arXiv:2608.25183 |
| (2,0) at general r and m², so the g = 0 formula as an upper bound: D = 5 − 12m² + 9m⁴ is the zero of δ | arXiv:2403.00906 eqs. 3.10 to 3.12 |
| low spins control the bound (numerical, m² = 0, levels ≤ 14) | arXiv:2403.00906 Sec. 3.3 |
| part 2; that the g = 0 bound is attained at every level; the g = 1 formula | not found (search below) |

Search, 25 Dec 2026: web searches, and keyword and formula searches of the text of about 110 papers, mostly ones citing the key papers
(INSPIRE). Formulas often extract badly from PDFs, and most citing theses could not be downloaded, so a miss is possible.

**Disagreement with a published bound.** arXiv:2310.12207 (eq. 6.2) gives D ≤ 26 for all r ≥ 0 at m² = −1. Its (2,0) condition, eq. 5.5,
also allows D ≤ 26 + 4(D−1)r², which it drops because it wants r → 0 to be allowed. Part 2 covers 0 ≤ r ≤ 1, and D_c is above 26 at each r > 0 computed there:
35.4 at r = 1/2 and 45.54 at r = 1. A separate direct expansion in exact arithmetic finds no negative coefficient up to level 40 at
(r, D) = (1/2, 30), (1, 30) and (1, 45), and a negative (7,2) at (1, 46).

Not covered: g > 2 (the binding level keeps growing), m² outside [−1, 1/3], and scattering of more than four particles.
