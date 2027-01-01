# Can the GRH proofs help with string amplitudes?

Not directly. Those proofs run on integers (whole numbers) and primes, while our problem consists of inequalities about functions containing a freely adjustable real number. One idea does carry over, but only as an extra assumption that we
cannot yet justify physically.

## What was proved, and how well it is checked

The Riemann hypothesis (RH) is a long-standing conjecture about where the zeta function equals zero; it controls how evenly the primes are spread. The generalised version (GRH) says the same for a wider
family, the Dirichlet L-functions.

On 20 November 2026, Levent Alpöge of Anthropic, working with Claude, [released a proof of RH and GRH](https://en.wikipedia.org/wiki/Alp%C3%B6ge's_proof_of_the_Riemann_hypothesis) in Lean, a computer language in which every logical step
can be checked by machine. It ran to about 17 million lines, shortened later that month. Lean's core checker, the kernel, was rerun independently, and the Lean FRO and Mathlib Initiative, which look after Lean and its mathematics library,
certified it. No journal-refereed human-readable account exists yet; we read the first nine pages of [an exposition by W. D. Banks](https://arxiv.org/abs/2612.09198).

On 12 December, OpenAI released ["arithmetic tensor geometry"](https://en.wikipedia.org/wiki/Arithmetic_tensor_geometry), with further claims, including an extended RH for another family, the Dedekind zeta
functions (formalised in Lean). That Lean proof has been rerun, but, as Sutherland noted, rerunning does not show that the formal statements match the written papers.
We have only read [summaries](https://arxiv.org/abs/2612.39031) of this work. They describe it as assigning a geometric cost to tensors (multi-dimensional tables of numbers) and comparing two measures of a number: its size, and its divisibility by primes.

## How the first proof works

Following Banks: a lattice is a regular grid of points in many dimensions. The volume of its repeating cell (the covolume) limits how short a full set of independent arrows between grid points can all be.
Here the points are automorphic forms, which are highly symmetric functions.

The proof bounds that volume twice: from above, by building many short forms, and from below, by a number-theoretic identity called the product formula. The primes enter because certain quantities are divisible by them. The large terms cancel,
leaving: m times the error in counting primes is at most something that does not depend on m, the length of a chain of constructions. Choosing m large and dividing by it gives the small error wanted.

The smallest version of the idea: a nonzero integer has absolute value (size, ignoring sign) at least one.

None of the pages we read about these proofs mentions string theory or amplitudes.

## Why it does not apply here

A scattering amplitude is a formula for how likely colliding particles are to produce a given outcome. We ask whether basic rules force it to be the one from string theory.

A key rule, unitarity, says roughly that probabilities cannot be negative. With limits on growth at high energy, it gives inequalities between real numbers, with an adjustable number r left over. Nothing there makes anything an integer or
brings in primes. Nor does any of our theorems depend on GRH.

Our main theorems (14, 20 and 21) say that suitable amplitudes *exist*. Sharper tools cannot prove an exclusion there: under the present assumptions there is nothing to exclude. What is missing is a natural extra assumption that picks out the
string.

## The idea that transfers: size against divisibility

An amplitude has special points, called poles, where an intermediate particle is produced; the number attached to each is its residue. Measured in units of the square of the basic three-particle coupling strength, ours are
R_n(Y) = (1−Y+r)_n / (1+r)_n, where n = 1, 2, 3, … counts the mass levels, Y measures the momentum exchanged in the collision, and (a)_n means a(a+1)…(a+n−1).

**Proposition 22.** Let r > −1. If some fixed nonzero integer N makes N·R_n(Y) an integer for all n ≥ 1 and all integers Y, then r = 0.

*Proof.* At Y = 1, R_n(1) = (r)_n / (1+r)_n = r/(n+r). If r ≠ 0, this is not zero but tends to 0 as n grows. So for large n, N·R_n(1) is not zero and lies strictly between −1 and 1, which no integer does. Conversely, at r = 0,
R_n(Y) is the binomial coefficient "n−Y choose n", which is an integer. ∎

We checked this in exact arithmetic for r = 0, 1/2, 1 and 3.

The weaknesses: it is elementary and uses nothing from the GRH proofs. It holds for every value of the mass parameter m², so it fixes r but not m². Above all, the integer requirement is an assumption with no known physical derivation. In string
theory, integers come from the worldsheet, the surface a moving string sweeps out, so assuming them may amount to assuming the answer.

## A better-motivated condition: the low-energy constant

Put X = m² − s and Y = m² − t, and write H_r = ψ(1+r) + γ for the harmonic number continued to real r (H_1 = 1, H_2 = 3/2). Near X = Y = 0,

A = 1/X + 1/Y + H_r − ζ(2)(X+Y) + ζ(3)(X+Y)² − c_r XY + …, where c_r = Σ_{j≤r} H_j/j² for whole-number r.

This expansion is not ours: it is Eq. (15) of Cheung and Remmen, [arXiv:2302.12263](https://arxiv.org/abs/2302.12263). Multiple zeta values are the numbers, such as ζ(2) and ζ(3), that appear in string expansions. Each has a whole-number weight; ζ(k) has weight k.

**Proposition 23.** Let r > −1. The following are equivalent:

- (a) r = 0, the string;
- (b) the constant term H_r is zero;
- (c) A = 0 wherever X + Y = 0 (a "hidden zero");
- (d) every coefficient of degree k is a rational combination of multiple zeta values of weight k+1.

*Proof.* (a) gives (c), because A = Γ(X)Γ(Y)/Γ(X+Y) at r = 0 and 1/Γ(0) = 0. (a) gives (d) by the known expansion of that function. (c) gives (b): on X + Y = 0 the poles 1/X + 1/Y cancel, so A tends to H_r at the origin.
(d) gives (b): the constant would have weight 1, and there is no multiple zeta value of weight 1, so it is zero. (b) gives (a): ψ increases strictly for positive argument, so H_r = 0 only at r = 0. ∎

The zero fails along the whole line, not just at the origin. For 0 < |X| < 1, Eq. (13) of the same paper gives A(X, −X) = Σ_{n≥1} r/(r+n) · Γ(n+X)Γ(n−X)/(n!(n−1)!), and every term has the sign of r.
`multiparticle/lowenergy.py` checks the constant, the X and XY coefficients and the limit on the line at five values of r.

**What is known already.** We found no paper that states this equivalence, but the search was not exhaustive and each ingredient is published.

- Cheung and Remmen say that their expansion "apparently exhibits uniform transcendentality" for r ≠ 0 too. That is a different definition: it gives the harmonic number H_r weight 1. Condition (d) counts H_r as the number it is, which is rational for whole r. So (d) selects the string only
  under the stricter definition, and (b) or (c) is the safer statement.
- Zeros of this kind are already used to single out the string: [arXiv:2605.11084](https://arxiv.org/abs/2605.11084) does so at four points with positivity and a splitting condition, and [arXiv:2612.00152](https://arxiv.org/abs/2612.00152) at every number of particles with two further conditions.

**What it means.** At m² = 0, H_r is a direct contact interaction of four massless scalars. The second paper derives the zero from requiring that the scalars descend from gauge particles, so there (c) has a physical reason, unlike Proposition 22. For other m² the point X = Y = 0 is not low energy and we know of no such reason.
The proposition fixes r inside this one family only. It says nothing about m² or about other amplitudes.

## Where arithmetic does appear nearby

- **Adelic strings** combine the ordinary amplitude with versions built on p-adic numbers, which measure size by divisibility by a prime p. Freund and Witten's identity linking them is equivalent to a basic symmetry of the zeta function.
  [Jepsen](https://arxiv.org/abs/2211.01611) writes special five-particle adelic amplitudes as ratios of zeta functions and finds numerical positivity in some dimensions of space-time. Zeta zeros appear there as poles or zeros of amplitudes,
  so GRH could locate them. Whether that gives unitarity is untested by us.
- **Low-energy expansions.** At low energy, string amplitudes have coefficients made of zeta values at odd numbers. OpenAI claims these obey no hidden algebraic relations; if the claim holds, comparing amplitudes coefficient by coefficient
  would be rigorous. Proposition 23 does not need the claim.

## What would be worth doing next

The most practical step here is to borrow the method: formalise our Theorems 14, 20 and 21 in Lean, so a machine checks them.
