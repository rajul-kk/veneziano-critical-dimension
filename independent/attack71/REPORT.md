# Hostile review 71: Theorem V, Theorem Y and the bound pi²/6

Target: `tendim/EXCHANGE.md`, sections "A shorter route" and "Four gluons too". Scripts here: `signs.py`, `t8.py`, `forward.py`, `bound.py`, `rod.py`.

| result | mathematics | novelty | rating |
|---|---|---|---|
| Theorem V | survives; one line missing, two hypotheses to sharpen | not found in a short search | 3.5 to 4 |
| Theorem Y | survives; one convergence step to repair | a corollary of arXiv:2610.27084 (19 Oct 2026) | 1.5 to 2 |
| bound pi²/6 without N, with equality case | survives | **already published, same condition, same number, same equality case** | 1 as a new result (independent second proof) |
| V and Y together (four-gluon input C0, N and then C for the tower) | survives | the extension to the tower is the new part | 4 |

No fatal error in a proof. The fatal finding is about priority.

## Findings

**1. FATAL for the novelty of the bound, serious for Theorem Y: both are in arXiv:2610.27084, which the file does not cite.**
Wan, Wang, Zhou, "IR extremality and UV softness in string bootstrap", section 4. I read section 4 in the source.

| EXCHANGE.md | 2610.27084 |
|---|---|
| C0: G falls like e^{-pi abs(Im a)} at b = 0 | "forward ultrasoftness", eq. 4.2: e^{i pi alpha' s} A(s, -s-t) -> 0 at fixed t <= 0 near zero, motivated by KLT |
| -(M - 1/(ab)) at 0 is >= pi²/6 | eq. 1.2 and 4.9: A_00 >= alpha'² zeta(2) |
| proof: (3/2) int R >= pi²/4 | eq. 4.9: positive kernel 1 + (-1)^l cos(pi alpha' s), the same combination as R(t) + Re S(t + i pi) |
| equality: integer levels, parity -(-1)^m | eq. 4.10 |
| equality gives the string | section 4.3: monodromy relation, then Veneziano (4 <= D <= 10) |

Theorem Y is a short step from there. With N the factor sin(pi alpha' s) in their eq. 4.7 vanishes at every level, so A_00 = alpha'² zeta(2), and their section 4.3 gives the exchange relation. What Y adds is the remark that N forces saturation, and the direct proof.
Also related: arXiv:2612.00152 bounds an averaged fixed-angle falloff by the same F⁴ coefficient, and its string case saturates (eq. 27). That is another condition, but the same message ("faster falloff needs a larger F⁴").
*Fix:* cite both at the head of the section. State the bound as theirs with an alternative proof, and Y as a corollary. Remove any claim of novelty. What remains is the crossing-time reading and Theorem V.

**2. SERIOUS (physics wording): C is not "nothing crosses the string faster than light". It is stronger than causality in space-time.**
The time 2 pi alpha' E is the time of a signal that runs *along* the string. Light in space can take a short cut. For the rotating rod (`rod.py`, alpha' = E = 1) a signal along the string needs 6.28. Light sent straight from one edge meets the other edge after 2.96, a factor .47. For a string of small size the short cut is almost instantaneous. An amplitude with a delay between the two values violates C and no light cone. So C says "gluon 1 acts on the other edge only through the worldsheet". That is locality on the worldsheet, close to the assumption that a string is there.
*Places:* "Best version", the bold sentence under C, the corollary, "if gluons need the time ...".
*Fix:* "a signal that has to run along the string cannot arrive before light running along it". Say once that this is worldsheet causality.

**3. SERIOUS (physics argument): "the translation from times to a bound in s is the usual one for causal response functions" is wrong as written.**
In the pair's rest frame the delay grows with E, and e^{i pi alpha' E²} is not of the form e^{iET} with fixed T. The usual theorem (support in t >= T gives a bound e^{-T Im E}) does not apply.
A version that does work, for b = 0 and massive X: in the rest frame of X, with gluon energy w, a = -2 alpha' M_X w (one sign choice). So the factor is e^{i w T} with fixed T = 2 pi alpha' M_X, the crossing time of X itself. For X = g there is no rest frame, and for b not 0 or X' not X the momentum transfer needs a separate argument.
*Fix:* use this frame, and keep the sentence that it is an interpretation.
*Correct as stated:* sign (the factor decays for Im s > 0), size d(phase)/dE = 2 pi alpha' E at fixed b, and Delta tau = pi for every state. At fixed angle the delay has a further term. The delay and its picture (half an oscillation of the intermediate string, the ordering with poles in both s and u) are in arXiv:1504.05537, sections 2.3 and 2.5. Their E is the energy of one string, half of the E used here. This must be cited.

**4. MINOR (gap in Theorem V, step 5): the relation K = 0 is used and never stated.**
Step 2 with integer delta gives
s_a F12 + s_{a+b} F21 = (s_a s_c / s_{a+c}) [(-1)^delta Gbar - G].
So the same-edge relation of X1 needs Gbar = (-1)^delta G everywhere. Step 4 only shows that K has no poles at c = -m.
*Fix, one line:* X' is good too, so step 2 with X and X' exchanged gives F'12 = -(-1)^delta (s_a/s_{a+c}) Gbar. Compare with F'12 = -(s_a/s_{a+c}) G. Or: by 1 <-> 2, K has no poles in a either, so it is entire in a, and C makes it zero.

**5. MINOR (hypothesis): the range of b in X4 and C against polynomial polarisations.**
Tensors that depend polynomially on the momenta can raise the power: a^{1-b} becomes a^{1-b+p}. Then "b > 1" does not make h vanish. It does for b > 1 + p, and continuation in b gives the rest.
*Fix:* state X4 and C "up to a power p that depends on the tensors", and use large b. Say also for which b X4 is meant. The convergence step in finding 7 needs b slightly negative.

**6. MINOR (step 3, "a polynomial in a at fixed polarisation tensors").**
Transversality does not allow fixed tensors while a varies.
*Fix:* the residue is a polynomial on the variety of allowed momenta and polarisations at c = -m. That variety is irreducible in D = 10. The residue vanishes on a = N for infinitely many integers N, so it is zero.

**7. MINOR to SERIOUS (Theorem Y, step 1): X4 at b -> 0 with uniform logarithms is assumed, not derived.**
X4 is a statement at fixed b. "M - 1/(ab) is O(ln a / a)" needs uniformity in b.
*Repair without logarithms:*
- At b = -e the function M decays, so M - 1/(ab) = -sum rho_m(b)/(a+m), with rho_m(b) >= rho_m(0) >= 0, since Gegenbauer polynomials are at least 1 for arguments above 1.
- At a = 0 this sum is finite, so sum rho_m/m converges, and dominated convergence gives the limit b -> 0.
- P(a) = a sin(pi a) G(a) is an even polynomial with abs(P(m)) = pi m abs(sigma_m) <= pi m rho_m. So sum abs(P(m))/m² is finite, and P is constant.

This also supplies the limit used in step 2 and in the bound.

**8. MINOR (meaning of N): N contains more than equal spacing.**
The alpha' in N is the one in the decay rate C0. The rescaled string kappa² M(kappa a, kappa b) with kappa = 2 has equal spacing and obeys C0 and positivity, but its levels are half-integers. So N says "the level spacing equals the inverse of the delay rate". This is part of what the exchange relation gives. "No exchange relation is assumed anywhere" is literally true but should name this.
*Fix:* add the sentence.

**9. MINOR (code and wording).**
- `exchange.py`: `trees` and the string part of `edges` return G with the opposite sign to the text. Only absolute values are printed, so no number changes.
- "So the delay is exactly the light-crossing time": the argument excludes a larger rate. Factors such as e^{-sqrt abs(a)} are not excluded. Say "the rate cannot be larger".
- "The gluon is good" in Y needs all polarisations and directions. It holds, but give the reason (below).

## What I checked, by target

**1. Signs in V, by hand with delta not 0.** All correct.
- Poles: F12 (a: X1, 2X'), F21 (c: X2, 1X'), F'12 (c: X'1, 2X), F'21 (a: X'2, 1X), G (a: 1X, 2X'; c: X2, X'1), Gbar (a: X1, X'2; c: 2X, 1X'). The four relations of step 2 follow.
- K = Gbar - (-1)^delta G vanishes at b = -n: there s_a = -(-1)^{delta+n} s_c.
- E = s_c K / s_{a+c} = (-1)^delta F12 - F'21.
- The bracket is right and means "Y is good", since delta + m = -(m of Y -> X') and (1Y|X') is the cyclic form of (X'1|Y).
- `signs.py` confirms the relations at delta = 0, 1, 2, -3 on a five-term string integrand to 1e-39, and that delta = .3 would give G poles in b. The functions obey X1 by construction, so this tests signs, not the proof.

**2. Analyticity.** h is entire. Discs, continuation in b and X4 for tensors are fine with finding 5. For string vertices the leading exponent stays 1 - b, because k2 contracted with a leg of X is -k1 contracted with it up to fixed terms. F12 (step 3) and E (step 4) have no polar divisor in b, so they are finite at a = large positive integer, b = delta + m - a. The span argument holds: at fixed P_Y the pair (X, 2) varies independently of (X', 1), and the part of the level orthogonal to the span does not couple to X.

**3. Induction.** Nothing hidden about the mass, norm or degeneracy of X'. Step 1 is an identity between two vectors made by two gluons, so it holds in front of any X, X'. States that do not couple to two gluons never enter. With finding 4, X1 is recovered in full and Theorem K applies.

**4. Theorem Y.**
- rho_m >= abs(sigma_m): at b = 0, t8F4 with conjugate polarisations is 16 (p.k)² abs(e1)² abs(e2)² for random complex polarisations (`t8.py`), and it is the same for both orderings. So M alone carries the inequality.
- Hence the norm of |1g> + (-1)^m |g1> vanishes for every direction and polarisation. The vector is zero, and all angles follow.
- Signs: rho = 1/m, sigma = -(-1)^m/m for the string. The comparison at the origin is right.
- Steps 2 to 5 of V use Q1 only through the twist and N. This includes the b-poles in step 3; n = 0 is the Yang-Mills vertex (S or X2).

**5. The bound.**
- Fourier step, signs and pi²/4 are right. A polynomially bounded e^{-pi abs(Im a)} is enough: g is analytic in the open strip, and one stops at Im t = pi - e and lets e -> 0. t = 0 is fine once sum rho/lambda is finite (finding 7).
- The partial fractions of G need one line: the difference is a polynomial by C0 and goes to zero on the imaginary axis.
- `forward.py`: mixtures of kappa = 1, 1.5 and 1.2, 2 satisfy the contour identity and the bound. kappa = .8 violates both, as it should.
- `bound.py`: a linear program over arbitrary rho >= abs(sigma) with 4, 8, 16 smeared decay conditions gives lower bounds 1.10, 1.31, 1.46 (grid .1) and 1.25, 1.42, 1.53 (integers), all below 1.645 as they must be. The grid minimiser moves towards sigma = 1, -1/2, 1/3 at 1, 2, 3. This is consistent with pi²/6 but does not replace the proof.

**6. Counterexamples.** None found.
- String plus e times Gamma(a+1)Gamma(b+1)/Gamma(a+b+2) fails rho >= abs(sigma) at level 7 (e = .05) or level 2 (e = -.05), and for any e not 0 at some level.
- kappa = 1/2 has integer levels but violates C0. kappa = 2 violates N. Mixtures with kappa > 1 violate N, and X4 at b < 0.
- For V: with non-integer delta the string-type functions have forbidden b-poles in G, as step 3 says.

**7. Status of C and C0.**
- Actual string trees obey both: G is a finite sum of Gamma(a-i) Gamma(c-j)/Gamma(1-b+k).
- C is X1 rewritten: step 2 plus X4 for F12 gives C back at fixed b > 1. The file says so. The gain is an inequality for one ordering in place of identities.
- C0 is weaker than the exchange relation: it concerns one line b = 0. Only with S, N, X4 and positivity is it equivalent.
- The Carlson remark is right: it is the standard lemma on functions of exponential type in a half plane that decay on the boundary (used to prove Carlson's theorem).

**8. Literature.** Read: section 4 of 2610.27084; sections 2.2 to 2.5 of 1504.05537; first pages and keyword hits of 2406.02665 and 2605.11084; the softness sections of 2612.00152; keyword hits in 2311.13631. 2406.02665 assumes falloff faster than any power, with no rate, plus an infinite set of momentum transfers where higher spins cancel. 2605.11084 takes monodromy as input. Neither contains the bound. Five arXiv queries and two web searches found nothing like Theorem V (massive external strings, falloff to exchange rule). This is a short search.

## Not verified

- Theorems F, I and K, on which the corollary rests. I only checked that V delivers their input X1.
- The Regge exponent for tensor legs in general, beyond the argument in target 2.
- The numbers of the "next section" counterexample, except by rerunning `exchange.py`: it runs and gives the quoted values.
- The proof in 2610.27084 that the monodromy relation fixes the amplitude (it cites 2605.11084).

## Wording to change

1. "What enters ... before light has crossed the string", "no signal crosses a string faster than light": see finding 2.
2. "So with C the whole tower obeys X1 and no exchange relation is assumed anywhere": add "N ties the level spacing to the delay rate, and C is equivalent to X1 given the rest".
3. "the F⁴ interaction is at least as strong as in string theory": keep, with the citation, and say "with 16 supercharges, at tree level".
4. "Prior work and rating" does not mention 2610.27084, 2612.00152 or 1504.05537. It must.
