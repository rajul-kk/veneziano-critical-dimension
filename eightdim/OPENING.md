# Eight dimensions: does the anomaly weight alone select the string theories? (30 December 2026)

Status: superseded by THEOREM.md, which proves a stronger statement without the scan (31 December 2026). Sources read: 2306.07766 (Lao, Minasian), 2605.19002 (Bossard, Lao, Minasian).

**Input.** In d = 8 with l vector multiplets the R^4 counterterm is arg Psi, with Psi a modular form on O(2,l).
- Weight, from the composite U(1) anomaly: (248 + n)/2 with n = l - 2, that is (246 + l)/2.
- Divisor: a simple zero where one W boson pair becomes massless, nothing else (as used in 2605.19002 for l = 2).
- 2306.07766 uses for l >= 3 only that the zeros lie on mirrors of a reflective lattice. It does not fix weight and multiplicity.

**Equation.** At a cusp where the lattice splits as U + U + K, with W boson root system of rank r = l - 2, the Borcherds identity A - C = 1 gives

    248 + dim G = 24 (C + 1),    all simple factors have the same C = h_dual / level.

Here lengths are those of the dual vectors that define the zeros, so B8 below is the W charge system C8 (e_i +- e_j, 2 e_i). If the W charges do not span, there are none.

**Scan** (`scan.py`, all semisimple algebras of rank <= 26, levels 1, 2, 3, 5, 7): only E8+E8, D16 (l = 18) and B8 (l = 10, the CHL string).

**Checks.** Narain lattice: weight 132 = (246+18)/2. CHL: 124 + 4 = 128 = (246+10)/2. The even unimodular lattice of signature (2,10), which passes 2306.07766's
reflectivity test and all conditions of our second paper, has weight 252 instead of 128, so it is excluded.

**To prove.**
1. The equation from the leading Fourier-Jacobi coefficient of Psi, at cusps without the splitting U + U + K and for duality groups smaller than the full one.
2. Holomorphy of Psi, its exact weight and the simple zeros for l >= 3: state as hypotheses, with the evidence.
3. Which lattices of signature (2,10) remain: combine with the cusp-changing argument of the second paper. Candidates: U+U+E8, U+U+D8, U+U+Z^8, U+U+D8*.
4. l = 3, 4, 5, 9, 11, left open by the second paper.
