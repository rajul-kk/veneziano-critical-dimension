# Hostile review of TENDIM.md and LOOP.md

Scripts: `loop_open.py` (loop from open-channel mode sums and Wick contractions, no theta functions), `misc.py` (the rest). Nothing imported from `tendim/`. Theorems 35, 39, 40, 43 are assumed, not re-refereed.
V = verified here (code or a complete hand argument), H = checked by hand reading only, S = suspected.

**No fatal error.** Theorem B is correct. Theorem E is correct given E. The weak points are what E contains, a product-group hole in the B -> C route, one wrong sign, and novelty.

## 1. Lemma 1: SURVIVES (proof too terse)
- V: with n = 8, six legs with k+ = 0 and complex null transverse momenta are on shell, conserve momentum, and reach any chosen integers in all successive channels. The bivectors k^eps with eps.k = 0 span all 28 of so(8).
- H: light-cone gauge at k+ = 0 needs transverse eps.k = 0. The note omits this. It is harmless: it removes the symmetric part and leaves exactly the rotation generators.
- H: the linear term also contains the orbital piece X^[j dX^i], with the zero mode of X. "Up to products of oscillators" must include it. It is subtracted with products of k = 0 emissions, which are themselves trees.
- H: complex or limiting momenta are enough. Residue amplitudes are polynomial, so they span the same finite-dimensional space.
- H: V is an irreducible unitary module and contains the gluon, so it is cyclic and nothing decouples.
- Not circular, but it takes the string's vertex operators as known, through Theorem 35. It is a statement about the known string, not a new derivation of the currents.

## 2. Assumption E and Theorem D: GAP (main weakness)
Theorem D is right as representation theory (H). The physics is in E.
- **E is nearly a worldsheet.** Eight bosons and so(8)_1 have c = 8 + 4 = 12, all of the light-cone central charge. E1 and E3 say that every open string is a module of this algebra with no internal factor. The answer o, v, s, c is then the standard O8, V8, S8, C8 list.
- **The reason given for E1 does not give E.** D9-D1 strings obey the same exchange rule at their D9 end. Yet they have half-integer oscillators in all 8 directions, ground energy +1/2 (NS) and 0 (R) (V), and are none of o, v, s, c. They are excluded only by ten-dimensional Poincare invariance. This must be stated in E.
- **The rule itself is not derived.** For legs that are not gluons it needs (R) or monodromy, which Theorem 43 assumes for gluons only.
- **E3 is needed for the intercept.** Shift s + c by any constant mass^2. The lowest 8_s + 8_c is the 16 of SO(9), and the higher levels already are SO(9) representations. So the spectrum passes Lorentz invariance, positivity and E1. Only closure of the Lorentz algebra with the same operators removes it (H).
- **E1 covers one edge.** Theorem E also needs emission from the other edge on s and c. SO(8) invariance probably fixes it (S); the note is silent.
- **WRONG DETAIL: "per colour-matrix entry" fails for a known theory.** The 0'B annulus is n nbar V8 - (n^2 + nbar^2)/2 C8 (hep-th/0204089, eq. 179 at m = 0; formula read there). So an entry carries either the boson tower or a fermion tower, never both: n_v - n_f is the matrix [[1, -1], [-1, 1]] over edge types. Only the sum over edge types has no tachyon pole. "n_v = 1 and n_s + n_c = 1 per entry" is therefore false entry by entry for the U(32) theory, one of Theorem C's own three outputs. As a statement about total numbers at order N^2 it is true. For SO(32) and USp(32) it holds per entry.
- **Other cases asked about.** Non-unitary and non-integrable modules: excluded by E2 only. Multiplicity spaces: harmless if they carry no energy; energy in them is excluded by E3 only. s against c: the loop cannot tell them apart, and the note does not claim it can.
- **Sectors with fewer colour indices** are invisible to the amplitude with gluons on both edges. "Exactly one tower" holds only for two-index strings.
- **Excluded by E:** branes at angles, brane-antibrane and non-BPS branes (open tachyon, or broken SO(9,1)); type 0 (closed tachyon); supergroup Chan-Paton factors (negative norm, E2). I found no known D = 10 theory that satisfies all hypotheses and violates the conclusion.
- *Repair (S):* unitarity may give E3. Closure with an internal factor needs internal c = 0, hence h = 0. That would replace "no further internal structure".

## 3. Theorem E, the loop: SURVIVES, with one WRONG DETAIL
V, `loop_open.py`:
- Bosons plus one fermion tower is independent of t and of the positions at 12 points.
- (bosons + n fermions)/(predicted tachyon term) -> 1, 0, -1 for n = 0, 1, 2 (0.99994, 0.00005, -0.99984 at t = 0.25). So the coefficient is (1 - n)(1 - a12)(1 - a34).
- The scalar factor scales as a12/2 in pi/t, which puts the pole at a = 2. The edge integral is 1 there, so K = -1 and K^2 = 1.
- GSO 1/2 and the weight: 16/2 = 8 states per tower. H: a Majorana-Weyl field in a hermitian matrix has 8 states per ordered entry. The U(N) antisymmetric plus conjugate has N^2 - N such units. So the weight is 1, not 2.
- H: the odd spin structure vanishes (at most seven independent vectors).

**WRONG DETAIL.** The constant is **-32 pi^4 a13 a14**, not +32 pi^4 a13 a14. My open-channel sum is -a13 a14 = +0.4914 at a12 = 0.37, a13 = -0.91. The author's `loop.py` prints +15.7248, while 32 a13 a14 = -15.7248. The script never compares the two.

"No pole gives n_s + n_c = 1" holds, given E, one simple colour group and n_v = 1.

## 4. Graviton paragraph: WRONG DETAIL (sign), spin 2 SURVIVES
- This is the same slip as in section 3, not a second one. At s = 0, a14 = -a13, so the residue is **+const a13^2**, not -const a13^2, the same sign as the tachyon term (V). That is the sign positive norms need (H): for these polarisations each pair acts like two identical scalars, and T12.T34 ~ a13^2 + a14^2 > 0 at s = 0. The note's sign would give the opposite.
- Degree 2 in a13 means spin 2 (H). For these polarisations the dilaton coupling ~ (k1.k2)(e1.e2) vanishes at s = 0, and F1^F2 = 0 removes the RR form.
- "Grows like the square of the energy" is ambiguous: a13^2 ~ E_cm^4. Say "square of the crossed invariant".

## 5. TENDIM
**Prop A: SURVIVES as a statement under (N).** V: from t8F^4 at level 1 the singlet norm is a positive number times 10 - D for D = 5 to 13 (D != 10), and zero at 10. H: I read Theorem 34 steps 1 to 4 and the n = 4 part of Theorem 35. They use D >= 4 or D >= 5 but not D <= 10, so the extension is legitimate, though (N) itself is stated only for D <= 10.
WRONG DETAIL: the chain table puts "D <= 10" after Theorem 43, which *assumes* D = 10. Proposition A follows from monodromy at n = 4 in general D, not from Theorem 43. The chain therefore does not derive a bound on D from its first row.

**Theorem B: SURVIVES.** Every step was rechecked by hand:
- The invariance of u and the weight are right, also for Dp-branes.
- Im tau never falls (V, 9000 random starts, lambda = 1.7, 3, 3.9, at most 6 rounds). The limit point lies in K.
- K touches the boundary only at 0 and i-infinity exactly when lambda < 4. u -> -infinity at both, and u is strictly subharmonic where f is not 0.
- No discreteness of the group is used, so non-discrete lambda is covered.
- The lambda = 4 example is right. There u grows without bound towards the third cusp 1/2 (V).
- COSMETIC: say "every finite value of u", since u = -infinity at zeros of f. The example is a function, not a known string theory.

**Theorem C.**
- GAP in the summary and chain table, **product groups** (H; Theorem C itself does state a single group). Under the vacuum-strip hypothesis alone, take U(N)^4 x U(2N). Join the four U(N) in a cycle by bifundamentals of alternating chirality and leave U(2N) without fermions. Bosons: 4N^2 + 4N^2. Fermions: 8N^2. So f = 0 and B1 to B3 hold. Every tr F^6 cancels, leaving products of traces, **for any N**. It passes by the note's own rule that form exchange removes every product of traces, which is generous. It is not a known string. It shows that "one simple colour group" carries the rank-32 result, yet the summary and chain table omit it. The per-edge form of Theorem E removes this example, so the two routes to Theorem C are not equivalent.
- WRONG DETAIL (small), **N >= 6 is not enough for SO(6).** V: tr F^6 = (3/4) trF^2 trF^4 - (1/8)(trF^2)^3 + 6 Pf^2. It is independent of lower *traces*, as the note says, but not of lower *invariants*: it factorises through the Pfaffian. S: a 4-form coupled to Pf(F) could cancel it. Require N >= 7 for SO(N).
- SURVIVES: the list for a simple group. At order N^2 one unit per entry allows only the adjoint, symmetric or antisymmetric. Mixed chirality would need two units.
- Fundamentals escape: U(N) or SO(N) with the antisymmetric plus 32 - N fundamentals also has no tr F^6. "Two colour indices" is the only thing that excludes them; say so.
- COSMETIC: the USp(32) theory is not simply "not supersymmetric". Supersymmetry is non-linearly realised, with the singlet as goldstino.

## 6. Honesty and novelty
Mostly candid: "What is assumed, plainly" is good. Problems:
- **Missing key reference.** Dienes, hep-th/9402006, sec. 3.1, states and proves that an S, T eigenfunction without tachyons and with negative weight has *all a_n = 0*, with the weight -4 superstring as its example. Its introduction gives the corollary that no physical tachyon requires space-time fermions. That is Theorem B at lambda = 1 for S-eigenfunctions, and the slogan of the chain. (The note does call lambda = 1, 2, 3 textbook; what is missing is that this was already applied to strings, with this conclusion.)
- **A cited paper says more than reported.** hep-th/0010154 notes that for an electric plus magnetic pair in type 0 the closed tachyon decouples and bosons match fermions exactly "level by level". That is the mechanism of Theorem E. The note says it found no level-by-level statement in that paper.
- The tachyon tadpole of type 0 branes and its cancellation are in the type 0 brane literature (e.g. hep-th/9811035, hep-th/9906101; read as search summaries only).
- Fermions from bosonic strings by truncation: hep-th/0106235, hep-th/0102132 (search summary only). Different method, should be cited.
- "Why fermions follow" oversells. The absence of a closed tachyon is still assumed, and Theorem E tests one pole for a list that E fixed beforehand.
- **The threshold lambda = 4 is in essence Hecke's.** With z = sqrt(lambda) tau the two moves are z -> z + Lambda and z -> -1/z with Lambda = sqrt(lambda): the Hecke group G(Lambda). Then lambda = 1, 2, 3, 4 are Lambda = 2cos(pi/3), 2cos(pi/4), 2cos(pi/6), 2, and Lambda = 2 is the theta group, where the note's example lives. arXiv:2007.13844 (its Theorems 4 to 6) quotes Berndt's account of Hecke's theory: for Lambda < 2 and not of the form 2cos(pi/m) the space of forms is zero, and otherwise a valence formula puts a non-negative number of zeros equal to a positive multiple of k (V, read there; stated for k > 0). For k < 0 the same formula has no solution (H), after replacing f by f plus or minus its transform, up to the constant phase delta. So the sharp threshold is a short corollary of known mathematics. I did not open the book by Berndt and Knopp itself.
- Not found: a string paper with the spacing condition, or the chain from bootstrapped gluon trees. The search was short.

## Ratings
- (a) Theorem B alone: **3**. Correct and neat. The core is classical and already used for strings; the spacing threshold is essentially Hecke's. What is left is the physical reading.
- (b) Whole chain: **4** to 4.5. The author's 6.5 is too high. Deriving E from trees with two arbitrary legs could lift it to about 6.

## Fix first
1. Sign of the loop constant and of the graviton residue; add a signed check.
2. Cite Dienes and correct the statement about hep-th/0010154.
3. Add Poincare invariance and the other edge to E; restate Theorem E for totals or per edge type, so that the U(32) theory obeys it.
4. State "one simple colour group" in the summary and table; SO(N) with N >= 7; take Prop A out of the D = 10 chain.
5. Credit Hecke theory for the threshold.

## Process
Neither note nor any existing file was edited. Papers were downloaded to temporary folders outside the project and deleted. The first batch was read with `pdftotext` and grep, not with `python -I`; the later batch with `python -I`.
