# If gluon sheets have a finite space to move in, there is gravity

Uses the loop of [FORCE.md](FORCE.md) (Theorem I) and the Lemma of [STRETCH.md](STRETCH.md). Checks: `python -B -X utf8 slide.py` (seconds). By hand, author only, not reviewed.

**In one paragraph.** STRETCH.md showed that gravity in d dimensions needs infinitely many stretched open strings, and had to assume how they scatter. Here they are produced from the gluons' own string tower. A maximally supersymmetric gauge theory has k = 10 − d scalars. Their expectation values are positions of the gluon sheets, and moving a sheet turns an ordinary string of the gluon tower into a stretched one. Suppose the space of positions is finite. Then one can move a sheet around it and come back to the same vacuum, but the string has become longer. The vacuum therefore contains both strings, and so on: one string for each closed path. These strings alone give an attraction 1/P² at small momentum transfer, and unitarity says that nothing can cancel it. So there is a massless spin-2 particle, also in four dimensions. Its strength is at least a constant times g⁴ over the volume of the space of positions.

## Setting

d dimensions, 4 ≤ d ≤ 9, k = 10 − d, gauge group U(N), 16 supercharges, coupling g. K₀ = (4π²α')^k g⁴/(2¹⁰π⁷α'²).

- **M1.** *Trees at the origin.* When all sheets coincide, the trees of gluons and scalars are those of the open superstring with d-dimensional momenta (string branch). Only the tower that appears as poles in these trees is used.
- **M2.** *Moving.* The vacua with commuting scalars Φ = diag(y₁, ..., y_N)/(2πα') are connected to the origin, all 16 supercharges are kept, and trees vary analytically with y.
- **M3.** *Return.* The positions y_i of one sheet form a space 𝓜, complete in the metric given by the scalar kinetic term. Points of 𝓜 are different vacua; when a path in 𝓜 closes, all of physics is the same as before.
- **M4.** *One loop.* Take scalars 1, 2 on a sheet i and 3, 4 on a sheet j, at generic separation y. Unitarity at order g⁴ with positive norms, any other states allowed; all states charged under both sheets are massive. Growth (I2) for small P² > 0, and at P = 0 too if there is no massless pole. Singularities at P² = 0 as in I3.

Scalars 1, 2 have the internal direction a, scalars 3, 4 the direction b ≠ a, both orthogonal to y where needed. In ten-dimensional terms this is the polarisation choice of Theorem I.

## Theorem JJ

1. *Flat positions.* 𝓜 = ℝ^k/Λ with a discrete group Λ of translations.
2. *Images.* At separation y there is, for every λ ∈ Λ, a bosonic tower of open strings between the sheets with α'M² = N + |y + λ|²/(4π²α'), N = 0, 1, 2, ... the levels of the gluon tower, with the gluon tower's couplings to gluons and scalars.
3. *Gravity.* *If 𝓜 has finite volume V, there is a massless spin-2 singlet. For 5 ≤ d ≤ 9* **κ_d² ≥ K₀/(2V).** *If the towers of part 2 and their superpartners are the only intermediate states, κ_d² = K₀/V, for d = 4 too.*
4. *In terms of a mass.* *Let m_max be the largest value that the mass of the lightest W boson between two sheets can take as the sheets are moved. If it is finite, 𝓜 is compact, and V ≤ v_k(2πα'm_max)^k. In four dimensions, under the last condition of part 3,*

**κ₄² ≥ 3g⁴/(8π⁴α'²m_max⁶).**

5. *Converse.* *If the towers of part 2 are the only intermediate states and 𝓜 has infinite volume, then κ² = 0.*

*Proof.*
1. With 16 supercharges the metric on the space of scalar vacua is flat. A closed path could rotate the k scalars, but the supercharges transform under these rotations, and all 16 are kept. So the group of the complete flat space acts by translations.
2. A constant commuting scalar background is a constant gauge field in the reduced directions. For a state with charges (+1, −1) under sheets i, j it shifts the internal momentum by (y_i − y_j)/(2πα'). Strings of the gluon tower have these charges. So their trees at y are the ten-dimensional trees with this internal momentum, and the mass is as stated. Now move y_i along a closed path of class λ. The vacuum is the same, but the string followed along the path has the offset |y + λ|. So both belong to the spectrum of the same vacuum. For generic y all |y + λ| are different, so the towers are different.
3. A gluon or scalar of nonzero momentum does not change the internal momentum, so each tower contributes separately. By the Lemma tower λ contributes K₀ f G_k(|y + λ|; P), with f the share of the bosons. For P → 0 the sum is dominated by |λ| ~ 1/P, where the loop variable w is large and f → ½ exponentially fast. A lattice has 1/V points per unit volume and ∫d^kℓ G_k = 1/P², so the towers give (K₀/2V)/P² (1 + o(1)).
   - *d ≥ 5.* With scalars outside, the transverse space has d − 2 dimensions. Average with the weight P^{d−3}(1 − P/λ₀)⁷(1 + 7P/λ₀), positive on every partial wave because d − 2 ≤ 9. All other states add positively, and ⟨1/P²⟩ is finite. Let λ₀ → 0. As in Theorem I the pole is there, is spin 2, and has at least the strength of the towers.
   - *d = 4.* ⟨1/P²⟩ diverges and the strength cannot be bounded in this way. Existence: suppose there is no massless spin-2 pole. Then I2 holds at P = 0 and the sum rule converges there. At P = 0 every partial wave is positive without averaging, and the images give Σ_λ G_6(|y + λ|; 0) ~ Σ |λ|^{−4}, which diverges on a six-dimensional lattice. Contradiction.
   - *Only these towers.* Then c(P) = K₀ Σ G_k and P²c → K₀/V.
4. The lightest W boson has mass dist(y_i, y_j)/(2πα'). If this is bounded, 𝓜 is bounded and complete, so it is compact, and it is covered by a ball of radius 2πα'm_max in its flat cover. For d = 4: 4π⁵α'⁴g⁴ · 6/(π³(2πα'm_max)⁶) = 3g⁴/(8π⁴α'²m_max⁶).
5. If Λ has rank r < k, the images fill r dimensions only, and P²c → 0. ∎

## Reading

- **Gravity from gauge theory data in four dimensions.** The input is a four-dimensional gauge theory with string-like trees, 16 supercharges, and W masses that cannot be made arbitrarily large. The output is a massless spin-2 particle.
- **The other half of a known argument.** Bedroya, Hamada, Montero and Vafa ([2110.10157](https://arxiv.org/abs/2110.10157)) argue that in quantum gravity with 16 supercharges and d > 6 the space of brane positions must be compact. Here a compact space of positions implies gravity. Together: for weakly coupled gluons of this kind, *gravity exists if and only if the sheets have a finite space to move in.*
- **What replaces S1.** STRETCH.md assumed the trees of all stretched strings. Now they follow from the trees of the gluon tower and from M2 and M3.

## Cross-checks

- *N = 4 Yang-Mills theory in flat space:* positions fill ℝ⁶, no gravity. Right.
- *Five-dimensional Yang-Mills theory on a circle, little strings:* some scalars are compact, others not. Infinite volume, no gravity follows. Right.
- *Ten-dimensional Yang-Mills theory on a six-torus:* all six scalars are compact and there are infinitely many W towers. As a field theory it has no gravity, but it violates M1 and the growth condition: it needs a completion.
- *D3-branes on a six-torus:* κ₄² = κ₁₀²/V with κ₁₀² = K₀. Equality in part 3.
- *Numbers:* `slide.py` sums the images for k = 1, 5, 6 and finds P²c → K₀/V.

## Weak points

- M1 in d dimensions is an assumption, as before (J0 of NINE.md).
- M3 is an assumption about the global structure. That closed paths lead back to the same physics is what "compact" means here. It cannot be seen in perturbation theory around one vacuum.
- Without supersymmetry the sheets would feel a force and there would be no space of positions. So nothing follows for the real world, where the known gauge theories have no such scalars.
- On a compact space the total charge of the sheets must vanish, which needs further objects (orientifolds) that break half of the supersymmetry of the bulk. Then 𝓜 is a quotient by reflections, with images on both sides. Order g⁴ between two sheets is not affected, but M2 and M3 have to be read with care.
- In d = 4 the strength is fixed only if there are no other intermediate states.
