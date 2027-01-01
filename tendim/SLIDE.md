# If gluon sheets have a finite space to move in, there is gravity

By hand. Two reviews (`independent/attack82`, `independent/review74`), repairs included. Theorem MM has its own review (`independent/attack85`). Uses Theorem I ([FORCE.md](FORCE.md)) and the Lemma of [STRETCH.md](STRETCH.md). Checks: `python -B -X utf8 slide.py` (seconds).

**Idea.** The scalars of a maximally supersymmetric gauge theory are positions of the gluon sheets. Moving a sheet stretches the strings that end on it. If the space of positions is finite, a sheet can go around it and return to the same vacuum with a longer string. So the vacuum contains one string for each closed path, and together they give the attraction 1/P² of a massless spin-2 particle.

## Assumptions

4 ≤ d ≤ 9, k = 10 − d scalars, gauge group U(N), coupling g, K₀ = (4π²α')^k g⁴/(2¹⁰π⁷α'²).

- **M1.** With all sheets together, trees with any number of gluons and scalars are those of the open superstring with d-dimensional momenta.
- **M2.** Commuting scalars Φ = diag(y₁, ..., y_N)/(2πα') give vacua connected to this one, with all 16 supercharges and trees analytic in y.
- **M3.** The positions of one sheet form a complete space 𝓜 (metric: the scalar kinetic term) without branch points, that is, a quotient of ℝ^k by a discrete group once it is flat. The other sheets stay fixed. When a path in 𝓜 closes, all of physics is the same as before.
- **M4.** Scalars 1, 2 on sheet i scatter off scalars 3, 4 on sheet j at generic separation y, with internal directions a ≠ b. For d = 9, where k = 1, use gluons with ε₁ = ε₂ ⊥ ε₃ = ε₄ instead. z₁, z₂ < 0 are fixed. At order g⁴: unitarity with positive norms, any other states allowed, and all states charged under both sheets massive. Growth: A = o(t²) at each small P² > 0. *For d ≥ 5 also the control near P = 0 of I2 in FORCE.md, in the measure of the average used here (attack101). Not for d = 4: there it would forbid the 1/P² of a graviton, and the proofs do not use it (attack104)*; singularities as in I3.
- **M5** (d = 4 only). Let c̃(b) be the Fourier transform of the other states' contribution to the t² coefficient, cut off smoothly at P < λ₀ and subtracted at a fixed b₀. It does not increase with b at large b. M5 is assumed. It does not follow from positivity, growth and crossing ([REGGE.md](REGGE.md), which also gives a replacement).

## Theorem JJ

1. To leading order in g, 𝓜 = ℝ^k/Γ, with Γ a discrete group of translations y → y + λ (λ ∈ Λ) and possibly reflections y → λ − y.
2. For every image y' of y_i there is a supersymmetric tower between the sheets with α'M² = N + |y' − y_j|²/(4π²α'), N = 0, 1, 2, ..., and the couplings of the gluon tower.
3. If 𝓜 has finite volume V, there is a massless spin-2 singlet with **κ_d² ≥ K₀/V**, for 5 ≤ d ≤ 9, and for d = 4 under M5. If these towers are the only intermediate states, κ_d² = K₀/V, and M5 is not needed.
4. Let m_max be the largest value the mass of the lightest stretched W boson between two sheets can take. If it is finite, 𝓜 is compact and V ≤ v_k(2πα'm_max)^k (v_k: volume of the unit ball). So κ_d² ≥ K₀/(v_k(2πα'm_max)^k), and in d = 4, under M5: **κ₄² ≥ 3g⁴/(8π⁴α'²m_max⁶)**.
5. If these towers are the only intermediate states and V is infinite, κ² = 0.

*Proof.*
1. With 16 supercharges the metric is flat, up to gravitational corrections of higher order in g. The other sheets are fixed and keep the same 16 supercharges, so a symmetry around a closed path must commute with all of them. On the 8 + 8 states of the multiplet only ±1 does, so the scalars keep or all reverse their sign.
2. A constant commuting scalar is a constant gauge field in the reduced directions: it shifts the internal momentum of a string between i and j by (y_i − y_j)/(2πα'). This gives the trees and masses at y. Moving y_i along a closed path restores the vacuum but turns the offset y_i − y_j into y' − y_j, so both strings are in the same spectrum. For generic positions the lengths differ. A reflection also reverses the charge under sheet i, which enters twice in the loop, so the sign is the same.
3. By the Lemma each tower with its superpartners, which M2 keeps, contributes K₀ G_k(ℓ; P) ≥ 0. Terms that depend on the angle between the polarisations and the offset have too few fermion zero modes and cancel in the multiplet. Since ∫d^kℓ G_k = 1/P² and the images have density 1/V, the sum is (K₀/V)/P² (1 + o(1)) as P → 0.
   - *d ≥ 5:* average with P^{d−3}(1 − P/λ₀)⁷(1 + 7P/λ₀), with λ₀ below the lightest pair of stretched strings. It is positive on every partial wave in d − 2 transverse dimensions. (For gluons in d = 9 use P^{d−5}.) Other states only add, and ⟨1/P²⟩ is finite. Let λ₀ → 0 and conclude as in Theorem I.
   - *d = 4:* ⟨1/P²⟩ diverges. In impact parameter the images give −(K₀/2πV) ln b at large b, and by M5 the other states cannot weaken the fall with b. With I3 the singularity is a pole of at least this strength.
   - *Only these towers:* c(P) = K₀ Σ G_k, so P²c → K₀/V.
4. The lightest W mass is dist(y_i, y_j)/(2πα'). If it is bounded, 𝓜 is bounded and complete, hence compact, and a ball of radius 2πα'm_max covers it. For d = 4: 4π⁵α'⁴g⁴ · 6/(π³(2πα'm_max)⁶) = 3g⁴/(8π⁴α'²m_max⁶).
5. The images fill fewer than k dimensions, so P²c → 0. ∎

## Checks

- `slide.py`: P²c → K₀/V for k = 1, 5, 6.
- D3-branes on a six-torus: κ₄² = κ₁₀²/V with κ₁₀² = K₀, as in part 3. The consistent version has orientifolds and 𝓜 = T⁶/ℤ₂, which part 1 allows.
- N = 4 Yang-Mills theory in flat space, and little strings: V is infinite, and no gravity follows. Right.
- Ten-dimensional Yang-Mills theory on a six-torus has compact scalars and no gravity, but it violates M1 and the growth condition.

## Without string trees

**Theorem MM.** *Let 5 ≤ d ≤ 9. Assume 16 supercharges, M3 with finite volume V' of 𝓜 in units of the W mass, and M4 without any string trees; the average ⟨c⟩ over P < λ₀ is then finite, and c is taken at leading order g⁴. Suppose that every stretched W multiplet with mass up to Λ is produced from two scalars as in Yang-Mills theory, for energies between 2m and 2√C m with a fixed C > 1. Then*

**Λ² ≤ 2V'⟨c⟩/(s_k γ_d(C) g⁴) · (1 + O(D/Λ))** *for Λ > 8D, with D the diameter of 𝓜 in the same units.*

*So the production of stretched W bosons cannot follow Yang-Mills theory at all masses.* (In d = 8 and 9 a single W already violates I2 if it does so at all energies.)

*Proof.* Closed paths give one W multiplet for every image, as in part 2 of JJ. (Only the gauge field and the mass formula are used.) In the window of energies the absorption is that of Yang-Mills theory. It contributes γ g⁴m^{d−8}(1 + O(λ₀²/m²)) to ⟨c⟩, with γ = γ_d(C) > 0 (computed in the review). All other absorption is positive after averaging. For large m the number of images with mass near m is s_k m^{k−1}dm/V', with s_k the area of the unit sphere in k = 10 − d dimensions. So ⟨c⟩ is at least γ g⁴ s_k ∫m^{9−d}m^{d−8}dm/V' ~ g⁴Λ²/V'. ∎

*What it says.* The sum is the known quadratic divergence of ten-dimensional Yang-Mills theory at one loop. New at most: other states cannot cancel it, because of positivity. It does not force gravity. In string theory each image, summed over its tower, keeps exactly the Yang-Mills strength at P = 0. Heavy images drop out only at P > 0, and this gives the graviton pole.

The theorem says little: nobody expects very heavy images to be produced as in Yang-Mills theory. Rating 2 to 2.5.

## Weak points

- M1 is assumed. So is M3, which cannot be seen in perturbation theory around one vacuum and may be close to assuming a torus.
- In d = 4 everything rests on M5 or on having no other states. Positivity alone does not suffice: other states could cancel the pole at every P > 0. An earlier version claimed existence from growth at P = 0. That is wrong: with four or five compact directions it would give a graviton where part 5 gives none.
- M1, M3 and finite volume together nearly say "D-branes on a torus or its reflection quotient", where the answer is known.
- Without supersymmetry there is no space of positions, so nothing follows for the real world.

**Prior work.** The images are those of Taylor, [hep-th/9611042](https://arxiv.org/abs/hep-th/9611042), read backwards. Vafa, [hep-th/0509212](https://arxiv.org/abs/hep-th/0509212), links finite scalar volume to a finite Newton constant. [2110.10157](https://arxiv.org/abs/2110.10157) argues from gravity to compact brane positions, but for branes with p < d − 2, not for sheets that fill spacetime. A derivation in the present direction was not found in a short search.
