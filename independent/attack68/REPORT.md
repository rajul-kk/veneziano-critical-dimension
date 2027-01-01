# Hostile review 68: the gravity shortcut test, Theorem T, Proposition U

Target: `tendim/EXCHANGE.md`, `tendim/shortcut.py`. Own scripts here: `fock.py`, `high.py`, `norms.py`, `two_only.py`, `asym.py`, `exch.py`. S = 50 of the "every" column was not judged (withdrawn by the author during the review).

| target | verdict | rating |
|---|---|---|
| A. Shortcut test | stands with changes: numbers right, explanation incomplete, heading too strong | 2 to 2.5 |
| B1. Theorem T | stands with changes: no wrong conclusion found; one overclaim, two small proof gaps | 3 |
| B2. Proposition U | stands | 2 to 2.5 |

No fatal error found.

## A. Shortcut test

### Is the code right? Yes, for S <= 40

Two independent codes, both sensitive to ratios below 1:
- **every**: explicit covariant Fock states in the scattering plane, 23 spectator oscillators, 2 ghosts, exact Beta integrals (no trace formula, no interpolation).
- **two**: Gram matrix of random directions in all d-1 dimensions (up to 2905 directions), pseudo-inverse, no harmonics. For (4,0), (6,0), (8,0) at d = 25 a rotation-averaged Gram matrix.

| d, S = 28, M2 = 2 | pair | own ratio | shortcut.py |
|---|---|---|---|
| 10 | (1,1) | .997476 | .997476 (8 angular nodes) |
| 10 | (3,1), (3,3), (4,0) | .921199, .829969, .846147 | same six digits (8 nodes) |
| 25 | (3,2), (3,3) | .945741, .895973 | .945741, .895972 (8 nodes) |
| 25 | (3,0) | .950361 (24 and 40 nodes) | claimed .9504 |
| 25 | (4,0) | .891760 | claimed .8918 |

At fixed angle "two" agrees to 1e-13 (Gram matrix with all directions) or 4e-9 (averaged) and "every" to 1e-5 or better. The table's .8963 for (3,3) and .9980 for (1,1) use 24 nodes; my 8-node values differ from them by the same grid effect that moves (3,0) from .9456 to .9504. The pointwise agreement is the real check.

The cutoff 1e-10 on the norms c_l^2 is harmless: in 60-digit arithmetic the smallest genuine norm is 2e-7 of the largest up to level 34, only the null l = 0 state at level 1 is dropped, and rounding is below 1e-9 (`norms.py`).

### Findings

**A1 (gap). The stated asymptote lacks its exponential factor, and the whole table lies far below the regime where the stated law holds.** Location: "'every' is itself not a clean S^2 ... expected to go like S^2/ln^((26-d)/2) S".
Integrating S^(2-k^2/2) exp(ik.Delta) over the 26-d transverse momenta, with Delta^2 = 4 pi^2 M2 at alpha' = 1, gives

Im A/S^2 ~ C L^(-(26-d)/2) exp(-2 pi^2 M2 / L), L = ln S + c0.

One constant c0 per row set (0.2 to 0.6) then fits "every" for 14 <= S <= 40 to 1 to 3 per cent, over a factor 25 in the values; without the exponential the misfit in ln is 0.2 to 1.8 (`asym.py`). At S = 40 the factor is 5e-5 for M2 = 2 and 2e-3 to 4e-3 for M2 = 1.2; it is of order one only for ln S of order 2 pi^2 M2 = 24 to 40. So the growth of "every"/S^2 at d = 25 is the strings slowly spreading across the gap between the sheets. The power of ln S is right as the final law, and so are its consequences (the full P = 0 sum rule diverges at d = 25 and converges at d = 10). The fit is also good evidence that "every" is right.
*Repair:* add the factor and say that every row is pre-asymptotic. S -> infinity cannot be read off the table.

**A2 (gap). The share alone does not answer the question; the needed argument is missing, but the data support it.** The question is whether "two"/S^2 falls faster than 1/ln S. A share falling like 1/ln^q S with small q would still give a divergent sum rule where "every" is S^2. The author never says this. Local slopes d ln / d ln S, successive table rows:

| d, M2 | every/S^2 | two/S^2 | share |
|---|---|---|---|
| 25, 2 (9 to 38) | 5.65, 3.90, 3.09, 2.58 | 5.64, 3.70, 2.43, 1.23 | -.01, -.21, -.66, -1.34 |
| 25, 1.2 (9 to 40) | 2.25, 1.84, 1.57, 1.35 | 2.18, 1.53, .90, .26 | -.07, -.30, -.66, -1.09 |
| 10, 2 (9 to 38) | 1.50, 1.02, .74, .54 | 1.27, .29, -.45, -.94 | -.23, -.73, -1.19, -1.48 |
| 10, 1.2 (9 to 40) | -.14, -.21, -.26, -.31 | -.41, -.65, -.81, -.93 | -.27, -.44, -.55, -.62 |

- For a share 1/ln^q the slope is -q/ln S and *shrinks*. Here it grows in every row, so a purely logarithmic fall is not what the data show.
- New points at d = 25, M2 = 1.2: two/S^2 = 2.535e-4 at S = 40 and 2.437e-4 at S = 50 ("two" does not use the unstable routine). So in the closer model "two"/S^2 also turns over, near S = 45. With M2 = 2 the turnover was not reached for S <= 40.
- The mean level n + m grows about linearly in S (3.0, 5.5, 9.1, 14.6 at S = 14, 20, 28, 40, d = 25, M2 = 1.2). With the falling ratio per level this explains a fast fall.

This supports "no" as an extrapolation. It does not prove it: at d = 25, M2 = 2, "two"/S^2 still grows at S = 38 (slope +1.2), and all data are pre-asymptotic (A1).
*Repair:* state the convergence criterion, show the slopes, drop reliance on the share alone.

**A3 (wording). The heading "tested in a toy model, answer no" is too strong.** The text below it is careful, the heading is not. *Repair:* "toy model gives no support".

**A4 (gap in scope). The toy's S_2 is not the superstring's S_2.** The toy has one state per spin at each level. Two gluons carry 64 polarisation pairs, so S_2 there is a different fraction of each level (the file's own bound allows up to 62 per cent at level 6, and nothing better is known). Theorem I uses P -> 0 on coincident branes, whereas the toy has P = 0 and a gap that sets the energy scale (A1). The share is therefore not transferable, only the mechanism. The author says "not tested: the superstring", but the closing sentence "the expected route from six gluons to gravity finds no support here" is as far as it can go. *Repair:* one sentence naming these two differences. The decisive test would be the coincident superstring, where Im A/t^2 of the full tower is flat already at t = 3.5 (table in FORCE.md), so no gap effect is in the way.

**A5 (wording). The grid claim is false at the top of the range.** "Finer angular and x grids change the sums by about 1e-5" holds at d = 25, S = 28 (1.3e-5) but at d = 10, M2 = 1.2, going from 24 to 48 angular nodes changes "every"/"two" by 0.06/0.10 per cent at S = 28 and 0.31/0.65 per cent at S = 40. The shares move by at most .002. *Repair:* quote these numbers.

### Bias from M2, separation, tachyon, and the "six" set
- M2: the share at S = 28 is .739 (M2 = 2) against .694 (1.2) at d = 25, and .465 against .602 at d = 10. No uniform direction, same trend. The separation controls the energy scale (A1), and M2 -> 1 does not remove it.
- Tachyonic external strings: no sign of a problem. Both momentum transfers stay below threshold and the T < 0 integrals converge.
- "six" is right for the toy. X made from (aa, ab) and from (ab, bb) spans the same space, since the other edge only gives (-1)^N. Pairs (lightest, any) and pairs in S_2 x S_2 are what Proposition U allows at k = 2.

## B1. Theorem T

**B1.1 (gap in the claim, not in the theorem). "The relation between the two edges is a real gain" is an overclaim.** Location: opening paragraph, section "How much of this is a derivation", last row of its table.
W is imposed on three orderings, including G. X1 gives sin(pi c) G = +- sin(pi b) F12. At fixed b, P bounds the right side by a power, which *is* W for G. So, given P, the second relation implies W for G; and the theorem shows that W for G, with the first relation and four gluons, implies the second. This is exactly the equivalence the author admits for the same edge. Both relations have the same status: a growth condition in the pole-free channel, normalised by four gluons. What is shorter is only that the polynomial left over is removed by an operator induction instead of by X4.
*Repair:* say "each of the two relations is, given the rest, equivalent to W for the corresponding orderings", and drop "real gain" and the contrast in the table.

**B1.2 (gap, small). One copy of v is asserted before it is known.** End of step 2: "So T is one copy of the sector v". T is defined by scattering off gluons at *either* edge, but Theorem F applied to one edge only shows that T is a sum of copies of v, o, s, c for that edge's operators. Strings reached with V' could lie in other copies until V' = +-V is known, and step 4 uses "act irreducibly on T".
*Repair:* let T_0 be the space generated from the gluon by V alone (one copy). Step 4 gives D_m = 0 on T_0, because the polynomial commutators hold for all matrix elements into T. Hence V' maps T_0 to itself and T = T_0. Two sentences.

**B1.3 (gap, small). Last step cites a bound that P does not give.** "Bounded by a power at fixed b": for G, b is the channel without poles, and P speaks only of channels with poles. The bound follows from W (outside the discs |sin| is bounded below). *Repair:* cite W, for both functions.

**B1.4 (wording). W carries the exact rate pi.** "No power-law scattering takes place in the channel without poles" is much weaker than W. The author's own example has no power-law scattering there either: F21 falls like exp(-3 pi|Im b|/4), and still violates X1. *Repair:* "falls at least as fast as exp(-pi|Im|), up to powers"; the rate is the input. This also shows that W is a fine-tuned condition, not a generic growth bound.

**B1.5 (wording). Coefficient basis.** The growth conditions are for coefficients of a polarisation basis. For high-rank X, X' in D = 10 the monomials can be linearly dependent (antisymmetrising 11 indices), and gauge-invariant bases can have kinematic poles. *Repair:* impose the conditions on the amplitude for fixed polarisation tensors that are polynomial in the momenta, or say that a basis free of kinematic singularities is assumed.

### Steps checked by hand and found right
- Step 1: the norm is a combination of four-gluon residues, zero by Q1; positivity gives the vector identity; it extends to all X, X' by factorisation and to complex momenta by polynomial residues.
- Step 2: cancellation of the poles in a, b, c (needs Q3); power bounds on both families of lines; the lemma "polynomial on every line in both directions implies polynomial"; removal by X4 at real b > 1. No Carlson theorem is used, and none is needed. X4 alone would not do: H then has exponential type up to pi in a, and it is not zero at the integers.
- Theorem F, steps 1 to 5, does not use the other edge.
- Step 3: at b = 0 both sets of poles sit at the same integers and are simple; the residue is the stated difference of products.
- Step 4: D_m Y = 0 and V_{M-m} Y = 0 for infinitely many m do kill the polynomial; both facts are available. For null v the elements f^w with w null in v-perp span all 28 rotations: the null vectors span v-perp, and the quotient of the two-forms is the two-forms of a one-dimensional space.
- W and P hold for string trees.

### The flat-singularity example: does what is claimed
- u - 1 = 2z/(1+z^2) maps the disc onto the plane minus two real rays, so w is analytic inside, across the right half of the circle, and singular only on the arc i, -1, -i, where it is infinitely flat at i, -1, -i. w(z) = w(1/z) gives the twist (re-derived; residues agree to 1e-26).
- Residues at a = -n have degree at most n-1 in b, the same as for the string function.
- X4 follows from the contour argument, P from |1-z| >= sqrt 2 on the arc.
- The rate pi/4 is right: arg((1-z)/z) is -3 pi/4 at z = i. The two numbers quoted (Im b = 6, 12) give .28 pi. Going further, the local rate is .249, .240, .239 pi at Im b = 18, 24, 36. (My quadrature is unreliable beyond 36.) *Wording:* quote these, since the present two points overshoot the claimed rate.
- As the author says, positivity is not tested, so it is no counterexample to a theorem with positivity for all external states.

## B2. Proposition U

No error found.
- First case: the residue of the (2k+2)-gluon relation on the X pole and the X' channel leaves only the three slots of X1; the norm is a residue of a tree with k+1 gluons on each side; real momenta exist for any masses because energies may have either sign.
- Second case is Theorem H, Part 1.
- Count: a polynomial-size space at each level for fixed k, against exp(c sqrt N) states. Correct, and correctly limited to the superstring's own trees. The 126 of SO(9) does occur at level 2 (9 x 84 = 36 + 126 + 594) and two polarisations and one direction cannot make a four-form.
- The one-oscillator model has the stated properties and blocks only what the author says.

**B2.1 (wording).** "X' any string of T" is nominal: the relation is 0 = 0 unless X' is in S_{k+1}. The text says this only indirectly ("small gain"). *Repair:* say it in the statement.

## Not checked
"every" at S = 50; pairs with both levels above 3 against the Fock code; k >= 3; the superstring; the rest of the chain (Theorems 39, 43, F in detail, H, I, K); prior work (no literature search made).

## Rating
A 2 to 2.5, agreeing with the author. Theorem T 3: the author's 3 to 3.5 leaned on the two-edge part being a gain, which B1.1 removes. Proposition U 2 to 2.5. None of this changes Theorem K or the rating of the chain, except that "X1 replaced by W" should be read as a reformulation for both edges.
