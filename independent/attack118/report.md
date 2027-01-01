# Referee report: "Four-dimensional gluons on open strings need strong spin-2 exchange at the string scale"

**Verdict.** The conformal field theory inequality and the normalisation are correct. The physics headline is not: as worded ("colourless spin-2 particles below √2 M_s", "there is a massive spin-2 particle") it already follows, about 2000 to 7000 times more strongly, from the tree amplitude, because the first open-string Regge level has a colour-singlet spin-2 state at mass exactly M_s. The content is the statement about *closed-string* states. Second, the "strength" used is not the coupling to gluons, which vanishes at the end of the range. I repaired this: the on-shell version holds with nearly the same constant.

Rating **4/10** after repairs (2-3 as worded). Novelty **3/10**.

Scripts here, with outputs in the matching `.txt`: `lp.py`, `cert.py`, `gepner.py`, `throat.py`, `norm.py`, `extremal.py` (only shows where floating point fails).

## Fatal to the headline (repairable)

**F1. The headline is trivially true because of open strings.** Near s = M_s² the tree amplitude F(α')A^YM has the spin-2 residue (normalisation Tr T^aT^b = ½, helicities 1⁻2⁺)

  M → 4g²α' Tr({T¹,T²}{T³,T⁴}) ⟨13⟩²[24]²/(s − M_s²).

Since {T^a,T^b} = δ^{ab}/N + d^{abc}T^c, the singlet part is (4g²/(N M_s²)) δ¹²δ³⁴. Graviton exchange has κ²δ¹²δ³⁴⟨13⟩²[24]²/s. So a colourless spin-2 state of mass exactly M_s < √2 M_s couples to gluon pairs with strength 4g²/(3M_s²) for SU(3). This is 7000 (α = .022) to 2200 (α = .07) times the claimed lower bound. It follows from hypothesis T alone. It is the known C* resonance ([0806.3420](https://arxiv.org/abs/0806.3420), [0808.0497](https://arxiv.org/abs/0808.0497), [1006.3044](https://arxiv.org/abs/1006.3044)). The whole table ("below 1.14 M_s") and the "either or" are therefore empty as written: M_s itself is below 1.14 M_s.

*Repair, "In words":* "Then **closed-string** spin-2 particles lighter than √2 M_s, the graviton included, have a total strength of at least a fixed number times g⁴/M_s². These are distinct from the colour-singlet spin-2 open-string resonance at M_s, which couples at the larger order g²/M_s² and is always there. If the graviton alone is too weak, there is a massive closed-string spin-2 particle lighter than √2 M_s." Put "closed-string" before "spin-2 particle" in the theorem, the table header, "either or", and "spin-2 strength".

## Serious

**S1. The bounded quantity is not the coupling to gluons.** The form factor F(h) = Γ(1−4h)/Γ(1−2h)² is right, but F → −(1−2h)/2 → 0 as h → ½. F² = 0.76, 0.17, 0.031, 0.004, 0.0001 at h = 5/16, .35, .40, .45, .49. A closed state near √2 M_s nearly decouples from two on-shell gluons, so "couple with a total strength of at least" fails as a statement about gluons for the published functional. The "strength with which it couples to the energy of the brane" is also loose, since static energy also feels the spin-0 partner at the same mass.

*Repair (new, checked in `cert.py`).* Replace the theorem by its on-shell form:

> κ² + Σ_{0<m_i<√2M_s} κ_i² F(h_i)² ≥ c' g⁴/(2πM_s²), with F(h) = Γ(1−4h)/Γ(1−2h)² and h_i = m_i²/4M_s².

- One-derivative proof: take h\* = 0.498 and t = ½ in the existing proof. The light weight relative to the vacuum, ((h\*−h)/h\*)e^{−2πh/t}, is ≤ F(h)² for all 0 ≤ h < h\*. The maximum ratio is 1 at h = 0 and 0.48 for h > ¼. Hence **c' = 0.0020** with m < 1.411 M_s. The comparison with F² was made on 2·10⁶ points; for a proof add monotonicity (F² ≥ 1 on [0,¼)) and an interval check on (¼, .498).
- Polynomial of degree 7 with f̂ ≤ F² on the light range: **c' = 0.0042** (sign conditions by exact root count, light range on a dense grid).
- The grid linear program at degree 11-13 gives about 0.006, not certified.

**S2. "Two pairs of gluons that share no colour" do not exist for SU(3).** Such pairs need SU(4) or larger: (E₁₂, E₂₁) leaves only E₃₃, which is not traceless. For SU(3) the 4-index trace relation also mixes the symmetrised single trace with double traces, so the double-trace coefficient is not separately defined.

*Repair of W:* "The order-g⁴ non-planar annulus with one gluon pair on each boundary, i.e. the coefficient of Tr(T¹T²)Tr(T³T⁴) for general Chan-Patons. For SU(3) its closed-string poles in s, at s = 4h/α' ≠ n/α', are still well-defined residues of the colour-singlet channel." Then say what is measurable: a residue κ_i²F_i² of relative order g² against the string tree. It is not a cross-section bound.

**S3. Fermion parity must be the chiral one.** A super-primary with h = h̄ has integer spin, so its *total* worldsheet fermion parity is always even. "Even/odd fermion number" as written makes every state even and the scalar case empty. The needed datum is (−1)^{F_L} = (−1)^{F_R}.

*Repair:* "The closed theory has chiral GSO projections, so internal NS-NS super-primaries carry (−1)^{F_L}, (−1)^{F_R}, equal when h = h̄. If both are + the state is dressed with ψ^μψ̃^ν and gives spin 2 at m² = 4h/α'; if both are − it is dressed with the flat vacuum and gives a scalar at 4(h−½)/α'. N excludes type 0, where the identity is dressed with the flat vacuum and gives a tachyon."

With this wording the claim holds. Both kinds are physical. Primaries of undefined parity can be diagonalised, because the parity maps super-primaries to super-primaries at fixed weight. (+,−) states need half-integer h − h̄ and have no Ishibashi state. Scherk-Schwarz models only change which sectors are −. RR and NS-R/R-NS states do not enter the NS trace without sign, and none is spin 2 at the lowest level, except the massive partners of states already counted.

**S4. The link to 1206.5395 is missing, and it is the main ancestor.** Friedan, Konechny and Schmidt-Colinet ([1206.5395](https://arxiv.org/abs/1206.5395), PRL 109, 140401) bound g from below when the lowest bulk scalar dimension exceeds (c−1)/12. The contrapositive is "small g forces a bulk scalar with dimension ≤ (c−1)/12". The N = 1 analogue of the threshold is (c − 3/2)/12 = 5/8 = 2·(5/16), exactly the number here. The 1.118 M_s limit is thus the known threshold transcribed, and "the version without a gap" is the same functional with the light states kept.

*Repair, "What is known":* "The threshold h = 5/16 is the N = 1 analogue of the condition Δ > (c−1)/12 of Friedan, Konechny and Schmidt-Colinet, and the theorem is the quantitative contrapositive of their bound. New here are the superconformal case with its vacuum null state, the weighted sum over light states, and the translation to g, M_s and M_Pl." 1305.2122 is the Monster (c = 24) paper, not the general one.

**S5. The form factor and its open-closed mixing are known.** Dudas and Mourad ([hep-th/9911019](https://arxiv.org/abs/hep-th/9911019), eqs. 3.49-3.50 and section 4) give the same factor (equal by the duplication formula) for Kaluza-Klein gravitons and two gauge bosons, with its zeros, its poles at odd levels, and their reading as mixing with open singlets. *Repair:* cite it where the factor is introduced.

**S6. T is decoration.** T is not used in the proof. W already implies the tree amplitude, since the gluon vertex operators sit in the internal identity sector. *Repair:* delete T from the hypotheses and add a remark: "The monodromy theorem gives independent motivation for open strings; nothing below uses it."

## Minor

1. **c can be better.** An independent program reproduces 0.0021-0.0022 (one derivative) and beats 0.0044: 0.0051 at degree 7 on a grid, about 0.0067 at degree 11-13. Degrees above 13 fail in double precision. No certificate is claimed for these.
2. **The bound is far from any example found.** The smallest sum I found is 0.48 (Gepner 2⁶), 70-110 times the constant. Say so.
3. **"Elementary stack" can be dropped.** For Σa_i the open vacuum appears n ≥ 1 times, G² is the total coefficient, and the bound becomes n·c. The normalisation follows G_total. This covers diagonal gauge groups, and non-BPS branes, where the odd weight-zero state doubles the vacuum character and reproduces the √2 in the tension.
4. **Orientifolds.** The factor counting is right for a brane distinct from its image. For a brane equal to its image the vacuum appears once, all coupled states are invariant, and the bound is twice as strong. Add that sentence. Also say that tadpoles and background flux are ignored at this order.
5. "Stronger than gravity by the factor X at least" should be X − 1, because the sum includes the graviton.
6. **Couplings.** One-loop QCD (n_f = 6) gives α_s = .073, .0377, .0272, .0225 at the four scales. The table's .04 at 10⁹ and .028 at 10¹³ are rounded upwards, the non-conservative way. The effect on the mass bounds is negligible. The threshold 1.78·10¹⁶ GeV uses c = .00437 and scales as α(M_s)√c; the hand constant gives 1.25·10¹⁶. State which.
7. State that M_Pl is reduced (2.435·10¹⁸ GeV), that Tr T^aT^b = ½, and that M_s = 1/√α' (some authors use 1/(2π√α')).
8. h = ¼ is not exotic: it occurs in Gepner models and is the bottom of the throat continuum below. There the on-shell residue is a double pole that open-closed mixing resolves; "strength" of the closed state alone is ambiguous.
9. W should say "leading order in g_s, no RR flux, constant dilaton, compact internal theory with a unique vacuum". Stabilised non-supersymmetric vacua violate it at some order.

## Checked and right

- **Characters.** c = 9, exponent −3/8 + 1/16 = −5/16; vacuum null G_{−1/2}|0⟩ = 0; no other null states for h > 0. θ₃/η is invariant; 1/η(it) = √t/η(i/t).
- **Positivity.** The NS trace without sign is dual to ⟨a,η|…|a,η⟩ with equal spin structures, a true norm, so b² ≥ 0 for every super-primary, including degenerate ones (a sum of squares). N = 1 Ishibashi states need h = h̄, so there are no spinning ones.
- **The proof.** All derivative signs, the vacuum's subtracted part (≤ 0.63%), the open sign condition, t_max(3/16) = 0.658, and c(½,½) = 0.002167. `spin2.py 7 1e-7` reproduces 0.004378.
- **Normalisation.** κ² = α'g⁴G²/2π confirmed for D3, D5, D6, D7 and D9 from DBI, with G² read off numerically from the open spectrum, and for a D6 with windings (1,2),(3,1),(2,3) (`norm.py`). g² = 4πg_s for the D3 matches Tr T^aT^b = ½.
- **Form factor.** Derived independently. For J_z = 2 only the ψψ terms contribute, their correlator is constant on the disk, and ∫dθ/2π (2 sin θ/2)^{−α's} = Γ(1−α's)/Γ(1−α's/2)². With α's = 4h this is F.
- **Fractional branes** are covered: twisted closed states are states of the orbifold theory, which satisfies W. One node of C³/Z₃ is an elementary boundary with SU(3).
- **Threshold and "either or"** algebra.

## Non-toroidal tests (all consistent)

Compact Gepner models, A-type branes with L = 0 (`gepner.py`; normalised by S-matrix unitarity, 1⁹ checked against its open spectrum at t = 1):

| model | G² | first light h | G² + light sum |
|---|---|---|---|
| 3⁵ (quintic) | .0036 | .200 | 2.06 |
| 1⁹ | .021 | .333 | 1.56 |
| 2⁶ | .0078 | .250 | 0.48 |
| 6⁴ | .00067 | .125 | 1.23 |
| 1·4⁴ | .0027 | .167 | 0.92 |
| 3·8³ | .00056 | .100 | 1.49 |
| 5³·12 | .00085 | .143 | 2.23 |

G² alone is below c in several of these, so the light states are really needed there.

**Throat (little string type).** The localised brane in SL(2)₁/U(1), c = 9, the four-dimensional non-critical string. The internal space is non-compact, G = 0 and M_Pl = ∞. Open-closed duality with density ∝ sinh²(πp/√2) for h = ¼ + p²/2 (even) and cosh² for h = ½ + p²/2 (odd) checks to 15 digits (`throat.py`). The spin-2 continuum starts at m = M_s < 1.118 M_s and its strength below √2 M_s is 2.68. So little-string throats are no counterexample: the strength sits in the throat continuum rather than in large flat dimensions. This is worth adding to the paper.

**Outside W:** strongly warped RR throats, heterotic and strongly coupled models. Asymmetric orbifolds and non-geometric orientifolds are inside W if the closed theory has chiral GSO; not tested.

## Is it trivial?

As worded, yes (F1). As a closed-string statement, partly. That a low M_s needs weakly coupled bulk states is standard for large volume, and the non-planar annulus is known to be closed-string exchange. The geometry-free universal constant and the fixed mass window do not follow from that lore. Hypothesis W is strong: it is perturbative open-string theory in flat space. It does not assume the conclusion, but it does put closed-string exchange in by hand, so "gluons need spin-2 exchange" is not derived from gluons.

## Literature

- Annulus bootstrap: [1206.5395](https://arxiv.org/abs/1206.5395), [1305.2122](https://arxiv.org/abs/1305.2122), [2112.00750](https://arxiv.org/abs/2112.00750) (lower bounds only with a bulk gap; it remarks on supersymmetric sigma models and brane tension but I found no N = 1 bound in its text), [2506.17382](https://arxiv.org/abs/2506.17382) (mixed correlators, c = 3/2).
- Low-scale strings: hep-th/9911019 and the Regge papers above.
- Worldsheet derivations of light towers: [2405.03683](https://arxiv.org/abs/2405.03683) and [2603.11157](https://arxiv.org/abs/2603.11157) (abstracts read). These give parametric relations between gaps, cutoff and gauge couplings, some with open strings, and are the closest competitors in spirit. They must be cited and compared; I did not read them in full.
- Massive spin-2 swampland conjecture: [1811.07908](https://arxiv.org/abs/1811.07908), a cutoff given a light spin-2 state; a different direction.

Not found in short searches: the N = 1, c = 9 annulus bound, or a numerical lower bound on closed spin-2 strength in terms of g and M_s. Absence from a short search is weak evidence.

**New:** the N = 1 transcription with a summed light-state bound, its constant, and the translation to 4D couplings. **Not new:** the method, the threshold, the form factor, κ² ∝ g⁴/volume, and light Kaluza-Klein gravitons at low M_s.

## Strongest honest statement

> Consider a weakly coupled open-string vacuum with four free flat directions, a unitary compact N = 1 internal SCFT with c = 9, chiral GSO and no closed tachyon, whose gauge bosons with coupling g (Tr T^aT^b = ½) live on a brane given by a boundary state of that SCFT. At leading order the closed-string spin-2 states with m < √2 M_s, graviton included, satisfy Σ κ_i²F(m_i²/4M_s²)² ≥ c' g⁴/(2πM_s²), where κ_iF is the on-shell coupling to two gluons and c' = 0.0020 (one derivative) or 0.0042 (degree-7 functional; both numerical on the light range until an interval check is added). The same holds without F² with c = 0.0043, exactly certified. Hence M_s ≥ √(c'/2π) g²M_Pl, or there is a massive closed-string spin-2 particle below √2 M_s, in addition to the open-string resonances at M_s.

## Ratings

- **Overall: 4/10** after repairs (2-3 as worded). Correct, short and clean, with a real physical reading; but a weak constant and strong hypotheses.
- **Novelty: 3/10.** A new corollary of a known method.

## What would raise it most

1. **A near-optimal on-shell bound with supersymmetry and the RR channel, plus an extremal model.** Use N = 2 characters with integer charge, the GSO-projected trace, and several stacks (annuli between different branes, which constrain Standard Model-like sets). The examples lie at 0.5-2 and the bound at 0.004-0.007, so there is much room, though the no-supersymmetry optimum may itself be small. If an optimal bound is saturated by an identifiable model, this is a 5-6. **Feasible**: standard semidefinite or linear programming in high precision; the characters are known.
2. **Remove W.** Derive the open spectrum and closed-channel poles from the gluon trees by unitarity: glue F(α')A^YM into the non-planar one-loop cut and show that consistency forces closed spin-2 poles with this strength, without assuming a worldsheet. That would make T essential, turn "strings are assumed" into "gravity-like exchange is derived", and be a 6-7. **Doubtful**: the one-loop cut needs the trees of all massive open states, which gluon trees do not fix, and the internal spectrum has to be a free positive measure. A partial result for the massless-state cut, or for maximal supersymmetry, looks reachable.

---

# Second round (rewritten THEOREM.md, tower.py)

**Verdict.** The first-round errors are repaired, and the constants and the hand estimate w ≤ F² are correct. Proposition 1 is right in substance, and I verified its weak point (do gluons generate everything?) through level 3. But **hypothesis E as written is false for the D-brane examples it is meant to cover**: the bosons-in-the-loop part of the amplitude contains a closed tachyon. Also E, even repaired, does not imply B_j ≥ 0 as claimed. Both are repaired by stating E for the function Z(t), which makes plain that it is an open-closed duality assumption.

New scripts: `gen.py` (states generated by gluons), `loop.py` (tachyon, constants, w ≤ F²).

## Fatal as written (repairable)

**F2. "The part of this amplitude from bosons in the loop has … no tachyon" is false for the superstring.** The boson loop is ½[NS − NS(−1)^F]. Its closed dual contains the *unprojected* NS-NS exchange, including the closed vacuum ⊗ internal identity, with positive strength G² at m² = −2/α'. The fermion loop cancels it, not the boson loop. For the D3-brane, ½(θ₃⁴ − θ₄⁴)/η¹² grows as e^{π/t}, exactly the tachyon (`loop.py`); with fermions the sum is zero. The project's own FORCE.md says this (Theorem I, step 4: a tachyon pole at α'P² = 2 for the gluon tower alone). So E contradicts W, and "both hold for D-branes" is false. The theorem would have an unsatisfiable hypothesis in its main example.

Restricting to opposite helicities (1⁻2⁺; 3⁻4⁺) removes scalars from the poles, but does not cure S7.

**S7 (serious, same place). Positive residues do not give B_j ≥ 0.** B_j is what remains after removing the oscillators of the four flat directions. A pole at weight h also receives descendants of every h' = h − n. With B₀ = G² > 0, a B₁ that is slightly negative still gives a positive total residue at h = 1. The proof needs the sign of the *stripped* heavy coefficients. That exchanged particles come in such four-dimensional towers is a further assumption.

*Repair of both, exact text for E:*

> **E (closed side).** Let Z(t) = Σ e^{−2πt(h−3/8)} run over the internal states of all boson towers in the loop: a tower whose lightest state is a vector of mass² h/α' or a scalar of mass² (h − ½)/α' contributes the weight h. Assume Z(t) = Σ_j B_j e^{−2π(h_j−3/8)/t} with h_j ≥ 0 and B_j ≥ 0. Assume also that each term with h_j < ½ is a physical closed-string exchange with helicity ±2 between gluon pairs 1⁻2⁺ and 3⁻4⁺, with residue κ_j²F(h_j)² at mass² 4h_j/α'. This is open-closed duality with positivity for the internal part. It is not a statement about the boson loop alone, which has a closed tachyon that only the fermion loop cancels. It holds under W, where B_j sums squares of boundary-state coefficients.

Delete "E is a statement about exchanged particles. It does not assume … a conformal theory of the closed strings or a boundary state", and write: "E is weaker than W, since it uses no N = 1 structure in the closed channel. It keeps the main content of W, that the internal trace has a positive expansion in the dual variable."

*A real weakening is available.* The proof uses positivity of the heavy part only in the combination Σ_{h_j ≥ h\*}(h_j − h\*)B_j e^{−4πh_j} ≥ 0, i.e. at the single point t = ½. That one inequality can replace B_j ≥ 0 for heavy states. (For light states positivity is unitarity of the residue.)

## Serious

**S8. The spin-2 claim ("its internal state has odd chiral parity otherwise …") uses chiral parity, which O and E do not contain.** In a loop without chiral projection every closed internal state couples both as a scalar at 4(h−½)/α' and as spin 2 at 4h/α'. *Repair:* the clause "each term with h_j < ½ is a physical …" in E above. Then spin 2 needs no superconformal algebra: "The exchanged state has helicity ±2 in the light-cone frame, from ψ^iψ̃^j. It is massive for h > 0, so Lorentz invariance completes it to a multiplet of spin ≥ 2, and two vector indices allow no more than spin 2." Descendants are harmless: G_{−1/2} adds ½ to h and L_{−1} adds 1, so **every** internal scalar state with h < ½ is a super-primary under W.

**S9. O overstates what FORCE.md gives.** Theorem H there is about exchange relations with massive legs. It does not say that other towers have four free flat directions, one internal trace, or h ≥ 0, and it works with ten-dimensional towers. *Repair:* "O is an assumption. For the tower generated by the gluons alone it follows from Proposition 1; that other strings give Z₀ + Σn_i(…) with n_i ≥ 0 is assumed (true for D-branes)." Also add to O: "In the loop the string between the two colour groups contains the gluon tower at least once" (true for U(N), off-diagonal gluons), since this fixes the coefficient 1 of Z₀.

**S10. Status of c = 9 in Proposition 1.** The count and null-state argument are right. But c is not seen by the count: ∏(three oscillator sets)·(1 − q^{1/2}) is the same for any c without further null states. What the proof uses is the exponent 3/8 = ½ − 2·(1/16), i.e. "the gluon is massless at level ½" and "two transverse directions". The value c = 15 − 3D/2 = 9 is the central charge that the longitudinal states of a critical ghost system must have. The 15 is hidden in F A^YM, which *is* the critical superstring amplitude. So c = 9 is an output only in the sense that the superstring is an output of the gluon theorem. *Repair:* replace the last sentence of the discussion by "The exponent 3/8 follows from the massless gluon and two transverse directions. The value c = 9 = 15 − 6 is inherited from F(α'), which is the critical superstring amplitude."

## Gap closed: gluons generate the states

`gen.py` builds multi-gluon chains ⟨·|V P V P V|k⟩ in the D = 4 covariant Fock space with random null momenta and polarisations, each intermediate state on shell, and computes the rank of the Gram matrix of the residues:

| level α'M² | gluons in the chain | rank found | expected | negative norm |
|---|---|---|---|---|
| 1 | up to 3 | 7 | 7 | 0 |
| 2 | up to 3 | 24 | 24 | 0 |
| 3 | up to 3 | 67 | 68 | 0 |
| 3 | up to 4 | 68 | 68 | 0 |

So gluons do generate everything through level 3, and four gluons are needed there. (Floating point; the gap is 12 orders of magnitude.) `tower.py` counts physical states but does not test generation. *Text:* "Checked for the first three massive levels by the rank of multi-gluon residues; for all levels it is assumed." An all-level proof is missing. The proof's sentence "products of the operators … generate all oscillator states" is not one, because only integrated, on-shell projections appear in residues.

Without all-level generation the theorem still holds with a truncated Z₀, provided O allows the remainder as extra n_i ≥ 0. Under W the full module is automatic. Say this.

## Minor

1. The proof's "norm is positive for D < 10 by the no-ghost theorem" needs a citation (Goddard-Thorn, Brower).
2. "κ² … does not depend on the internal theory" under O and E: right, because the four-dimensional factor of the loop is universal and h = 0 enters as G². Say that G² is *defined* as B at h = 0, and that several massless spin-2 states, if E allowed them, would be summed.
3. "Constant without F² can be raised to 0.0043" is right, but it needs both channels in N = 1 characters, open towers included. Say so.
4. At h = ¼ F² is infinite; the theorem is then trivially true. Add "(states at h = ¼ exactly are excluded or resolved by mixing)".
5. "At one loop two groups of gluons exchange colourless closed strings" states E as a fact in the "In words" paragraph. Write "are assumed to exchange".
6. Mixed notation: "restricted to half-integer powers" applies to the product with the transverse factor, whereas Z₀ uses all of χ. That is correct, since odd internal states pair with even transverse ones, but it needs one sentence.

## Checked and right

- **Counting:** 2, 7, 24, 68; the identity of the two generating functions; G_{−1/2}|χ⟩ physical and null at the on-shell point, for any D; no other generic null states in D = 4.
- **Theorem algebra:** exponents, t² ≤ 8δ/3, the weight w, c(½, .502) = 0.002117, c(.498, ½) = 0.002006, recomputed with theta functions. Every closed term with h ≥ h\* is dropped with the right sign.
- **Hand proof of w ≤ F².** The identity |F| = uΓ(1+2u)/(2(1−2u)Γ(1+u)²) holds to 10⁻¹⁴. Both uses of log-convexity are valid. The factors are e^{−2π}/.996 = .001875; e^{.2π} = 1.874; e^{.36π} = 3.099; .00188e^π = .0435. All three ranges close. The true maximum of w/(u²/4) is 0.49, so this step is now **rigorous**, and c' = 0.0020 no longer rests on a grid.
- **Positivity under W:** each super-primary contributes b² times a module with non-negative coefficients, so B_j ≥ 0 for the total trace.
- **Consequences:** the "either or", the 1.2·10¹⁶ GeV, "in addition to the resonance at M_s", orientifolds, SU(3) and "What is not claimed" are now fair. The SU(3) line could add that the residues are in the colour-singlet channel.

## Strongest honest statement now

> Let the D = 4 gluon trees be F(α')A^YM. Their tower contains (verified for levels ≤ 3) the N = 1, c = 9 vacuum module over two transverse directions. Suppose the internal boson trace Z(t) in the order-g⁴ double-trace amplitude is this module plus non-negative terms with h ≥ 0, and suppose it has a positive expansion in the dual variable whose terms below h = ½ are physical spin-2 exchanges. Both hold for every D-brane in four free flat directions times a unitary compact N = 1, c = 9 theory with chiral GSO and no closed tachyon. Then the closed-string spin-2 states below √2 M_s, graviton included, satisfy Σκ_i²F_i² ≥ 0.0020 g⁴/(2πM_s²), with a complete hand proof from these assumptions.

## Ratings

- **Overall: 4.5/10** with E repaired; 3.5 as written, because the main hypothesis fails in the main example.
- **Novelty: 3.5/10** (was 3). Supplying the vacuum module from gluon trees is a nice, apparently new link, and it makes the first half of the title more than decoration. The bound itself is still the FKS functional, and the closed side is still assumed.

## Most promising feasible step towards 6-7

**Derive B_j ≥ 0 from unitarity instead of assuming it.** Take all pairs of gluon-tower strings, not only two gluons, on each boundary. At a closed pole of weight h the residues form a matrix over these pairs, and unitarity makes the *matrix* positive. Descendants of lower weights fill known Fock-space directions. Combinations of pairs that decouple from them, i.e. couple only to the lightest state ψ^iψ̃^j of a four-dimensional tower, see B_j alone. This would give B_j ≥ 0 from positivity of exchange, using couplings that the trees already supply. E would shrink to "the double-trace loop has only simple poles in the momentum transfer, and the full amplitude with fermions has no tachyon". Then T, unitarity and a mild analyticity statement would imply the bound.

- *Feasibility:* moderate. A first test, separating B₁ from the graviton's descendants at h = 1 in the torus example, is a small finite calculation. The hard parts are the odd-parity and fermion contributions, which must be separated by helicity, and an all-level generation proof.
- *Effect:* about 5.5, perhaps 6 if simple poles can also be traded for a growth condition as in Theorem I of FORCE.md. A 7 would need the remaining open-closed assumption removed altogether, or a near-optimal constant (examples 0.5-2, bound 0.002) saturated by a known model.

---

# Third round (EXCHANGE.md, exchange.py; re-check of THEOREM.md)

**Verdict.** The closed-channel mathematics (transform, density, thresholds (9 − D)/4, constant, growth law) is right. **Theorem B, the main claim, is vacuous**: the singularity it proves to exist in 0 ≤ m² ≤ 5/4 M_s² is already supplied by open strings, in two ways, and need be neither closed-string exchange nor a graviton. The first-round error F1 returns in a new form. What survives is a statement about *growth*: with the gluon tower in the loop, colour-disjoint forward scattering has a Regge singularity with intercept at least 11/8.

Checks: `exch.py` / `exch.txt`.

## Fatal

**F3. c(T) has an open-string double pole at T = M_s², below 5/4 M_s².** The vertex positions on one boundary give ∫dθ |2 sin θ/2|^{−α'T}. At every modulus of the annulus this has a pole at α'T = 1. For the leading closed level the exact factor is F(T)² with F = Γ(1−α'T)/Γ(1−α'T/2)². In `exch.py`, (1−α'T)∫ → 1/π at full modulus, and (1−α'T)² times the tower's leading continuum tends to a positive constant (about 33 with the momentum cut at p = 2).

- *Physics:* pair (1,2) makes the level-one colour-singlet open spin-2 state, which turns into the other group's singlet through the non-planar loop.
- *Regge language:* the open trajectory 1 + α'T reaches 2 at α'T = 1. The closed one, 2 + (α'T − 5/4)/2, reaches 2 only at 5/4. The open one leads for α'T > ¾.
- *Consequence:* Theorem A's "analytic for T < 5/(4α')" is false, and so is "up to terms regular below 3/α'", since the heavier closed levels have the same pole. In Theorem B the comparison of Taylor series can only give a singularity at or below **M_s²**, where a colourless spin-2 open resonance is known from the trees.

**F4. c(T) is already singular at T = 0 because of massless open strings, for every s₀.** The colour-disjoint loop contains the cyclic order 1, 3, 4, 2, which has a two-particle cut in T made of two open strings stretched between the colour groups. In Yang-Mills this is the box I(s,T) in the double-trace amplitude, whose s-discontinuity behaves like ln(T)/(sT) at *every* s, not only in the infrared. Removing massless pairs does not help. A pair (X,Y) of mass M with a massless string exchanged in both trees has Im A singular at

  T\*(s) = 4M⁴/(s − 4M²) → 0 as s → ∞

(`exch.py`: 0.67, 0.042, 0.004 at α's = 10, 100, 1000 for M = M_s).

So the Taylor series of c at T = 0 has zero radius, or infinite coefficients, for the gluon tower alone. The Vivanti-Pringsheim step is correct logic, but its conclusion is satisfied at m = 0 by a loop of massless gluon strings. The sentence "If c diverges at T → 0, the singularity is at m = 0", followed by "If m = 0, it is a graviton", would turn an infrared-divergent gluon box into a graviton. FORCE.md itself warns of this ("in four dimensions … the massless loop is infrared divergent").

*Repair of both. Replace Theorem B by:*

> **Theorem B′ (growth).** Assume U, and that the gluon tower is the full one of Proposition 1. Let Σ′ be the sum over pairs (X, Y) with both masses non-zero, which is finite at T = 0. Then for any further open strings, the order-g⁴ forward amplitude obeys Im A(s, 0) ≥ Im A_Σ′(s, 0). The complete tower grows like s^{11/8}(ln s)^{−3/2}, in D dimensions s^{(7+D)/8}(ln s)^{−3/2} for D ≤ 9. So, if Σ′ keeps this exponent, the colourless exchange has a Regge singularity with intercept α(0) ≥ 11/8, above that of any open-string trajectory (at most 1).

*Proof:* forward unitarity gives Im A = Σ|…|² for each pair, and the small-t part of Theorem A gives the exponent 2 − (9−D)/8. The open point is that removing pairs with a massless member must not lower the exponent. This looks true but needs an estimate; for D > 6 the forward sum is infrared finite and no restriction is needed.

*And Theorem A becomes:* "The *closed-channel (small-t) part* of the tower's loop is F-dressed exchange with spectral density ρ(p) at m² = (5/4 + 2p²)/α', i.e. the Regge cut α(T) = 2 + (α'T − 5/4)/2. The full c(T) has in addition open-string singularities: branch points from pairs of open strings starting at T = 0, and double poles at α'T = 1, 3, …"

*Delete* "exchange something colourless with spin 2 and mass at most 1.118 M_s" from "In words" and "Derived: …" from "What this settles". Replace with: "Unitarity and gluon trees force the colour-disjoint amplitude to grow at least like s^{11/8}, faster than any open-string exchange. To turn this growth into a particle below 1.118 M_s one needs the closed-string slope α'/2, which the gluon tower has and which is not shown for a general completion."

No repair keeps "mass ≤ 1.118 M_s" for a general completion: other strings can raise the exchange at T = 0 and nothing given here controls the slope.

## Serious

**S11. Theorem C: the constant assumes an equal fermion loop.** S(t) counts boson towers only. The vector-vector closed level gets equal contributions from the boson loop and, for a chirally projected theory, from the fermion loop (FORCE.md: "so both give the same positive amount"). U counts all pairs, and O does not fix the fermions. For type 0 branes (no fermions) the stated formula is too large by a factor 2, as FORCE.md's Theorem J says.

*Repair:* "κ² = α'g⁴(G_B² + G_F²)/(4π), where G_B² and G_F² are the limits of S(t) for the boson towers and of its analogue for the fermion towers. Without a closed tachyon G_F = G_B, because the scalar at m² = −2/α' has strength proportional to G_B² − G_F², and then κ² = α'g⁴G²/(2π)." The criterion for a graviton is that G_B² + G_F² is non-zero. In THEOREM.md add "for a chirally projected theory without closed tachyon" to "The constant does not depend on the internal theory".

**S12. Theorem C: "massless pole if and only if" is too strong, and open strings compete at T → 0.** The mean of S tends to G² if and only if the Laplace transform behaves like G²/(−T) for T → 0⁻ (Karamata, valid as S ≥ 0). That allows a massless continuum with weaker singularities beside it. In D = 4 the massless box also gives (1/(s₀T)) ln T in c(T).

*Repair:* "S(t) has mean G² if and only if the small-t part of c(T) behaves as const·G²/(−T) for T → 0⁻. Equivalently the graviton strength is the coefficient of 1/(−T) after s₀ → ∞, since the massless open loop contributes a term that vanishes like 1/s₀. It is a simple pole if the closed channel is discrete near m = 0."

**S13. Everything here needs Proposition 1 at all levels.** THEOREM.md can live with a partial Z₀. The exponent 11/8 cannot, since it is asymptotic. The rank test stops at level three.

*Repair, a proof sketch to be written out:* "Fix a null direction n. Emission of gluons with momenta along n acts on the tower as the transverse DDF operators A^i_m(n), so the tower is Fock(A) ⊗ M. The tower is Lorentz invariant, and in light-cone variables J^{i−} contains Σ(1/m)(A^i_{−m}𝓛_m − 𝓛_{−m}A^i_m) plus fermionic terms with 𝓖_r, where 𝓛, 𝓖 are the longitudinal super-Virasoro generators. Commutators of A^i_m with J^{i−} therefore generate 𝓛_m and, with a further J, the bilinears of 𝓖_r with ψ^j. So the tower is invariant under the parity-even part of the full algebra, whose action on the odd half of Fock ⊗ (vacuum module) is irreducible for c = 9. As the tower contains the gluon, it is everything." The separation of the transverse-fermion terms must be checked.

**S14. The counterexample is conditional and should be weaker.** "The gluon tower alone satisfies everything used here" is right at this order for the growth of the helicity-2 amplitude at T ≤ 0: intercept 11/8 < 2, no massless closed state. It is a fair counterexample to *this argument*. But its loop has a scalar tachyon in the helicity-0 channel, which the trees were assumed not to have. *Repair:* "It obeys U and G in the helicity-2 channel at order g⁴. It has a spin-0 tachyon, so it is not a consistent theory, and it is a counterexample to the method, not to the statement that consistent theories need gravity." In four dimensions it is non-critical and probably fails unitarity at higher order through the cut (Lovelace); say so.

## Minor

1. c(T) with kernel 1/s³ is not the s² coefficient away from T = 0: the crossed cut carries 1/(s+T)³, whose T-derivatives are negative. As a *definition* it is fine and has the same leading singularities; say it is one.
2. G is assumed for T ≤ 0 only, but step 4 of Theorem B needs a dispersion relation up to T = m². This is moot after the repair.
3. A pole of c at spin 2 excludes higher spin only with G extended. "So the spin is 2" also needs J ≥ 2 from the helicity difference; say both.
4. "Fewer than exponentially many" should read "ln N(m) ≤ (√5π − ε)m/M_s".
5. "Ten is the only one of these dimensions" is right. D = 9 gives a massless continuum with density p², not a pole.
6. "New: threshold (9 − D)/4": it is (c − 3/2)/24 for the longitudinal theory with c = 3(10−D)/2, the bottom of the N = 1 Liouville continuum. It is a corollary, not new.

## Checked and right

- **Tower in the loop.** Guaranteed for N ≥ 4: the intermediate strings E₁₄, E₃₂ are SU(N) gluon colours, and no closed-channel assumption (O or E) enters Theorem B. It does use Proposition 1 at all levels.
- **Internal trace.** The D = 4 tower is the physical space of (X,ψ)⊗(vacuum module), the gluon vertices act on X, ψ only, so the internal factor is just the character. Transform and ρ > 0 confirmed. The trace with sign gives weights 3/8 + p²/2 with density cosh + cos (checked), lowest spins ≤ 1 and first spin-2 at 4/α'.
- **Tachyon.** It is scalar, drops out for helicity difference 2, and its first spin-2 excitation is at 13/(4α').
- **Form factor.** At α'T = 5/4, F² = 0.76: it changes neither the location of the closed cut nor its sign. It does add the open double poles (F3).
- **Partial waves.** d^J_{00}(1+x) and d^J_{22}(1+x) have non-negative Taylor coefficients (checked to J = 11). Positivity holds pair by pair.
- **Finite threshold.** The density ~p² makes the closed part finite but non-analytic at 5/4. This would be enough for the comparison argument if nothing came earlier.
- **Theorem C.** Growth law ln N ~ √5π m/M_s and the torus normalisation, given S11 and S12.

## Is THEOREM.md repaired?

Yes for the fatal and serious points: E is stated for Z(t) as an open-closed duality assumption, the tachyon remark is right, O is labelled an assumption, c = 9 is called inherited, and generation is "verified through level three". Remaining:

- "At one loop two groups of gluons exchange colourless closed strings" is still stated as a fact. Write "We assume that …".
- "EXCHANGE.md shows how much of E follows from the gluon trees" must go or be reworded: "EXCHANGE.md derives the closed-channel content of the gluon tower alone and a lower bound on the growth with energy."
- Add the chiral-projection clause to Newton's constant (S11).
- Add one sentence that h = 5/16 is the N = 1 form of the FKS threshold (c−1)/12.
- "Spin 2 follows from helicity ±2" should add "and two vector indices".
- Cite Goddard-Thorn and Brower for the no-ghost theorem, and the worldsheet light-tower papers [2405.03683](https://arxiv.org/abs/2405.03683) and [2603.11157](https://arxiv.org/abs/2603.11157).

## Literature (short searches)

- **Lovelace 1971** (Phys. Lett. B34, 500): the non-planar loop has a cut in the momentum-transfer channel that becomes a pole of intercept 2 only at the critical dimension (summarised in [2201.00216](https://arxiv.org/abs/2201.00216)). Theorem A is its superstring version with the longitudinal states kept.
- **Dual topological unitarisation** (Veneziano; Lee; Chew and Rosenzweig, 1970s): unitarity sums over planar strings generate a colourless Pomeron, and the cylinder mixes with and shifts planar singlet poles. This is the closest ancestor of "loops of gluon strings force colourless exchange", and it contains the mechanism of F3. It must be cited.
- **N = 1 Liouville boundary states:** [hep-th/0202032](https://arxiv.org/abs/hep-th/0202032), [hep-th/0202043](https://arxiv.org/abs/hep-th/0202043). ρ(p) is the square of the basic discrete one-point function.
- **[2403.07064](https://arxiv.org/abs/2403.07064)**, Regge limit of one-loop string amplitudes: the right reference for the open/closed trajectories above.
- Not found: a positivity argument that any completion of the gluon tower has colourless intercept ≥ (7+D)/8. Weak evidence of novelty.

## Strongest honest statement for EXCHANGE.md

> The order-g⁴ scattering of colour-disjoint gluons, with only the gluon's own string tower in the loop, contains closed-channel exchange with a continuous positive spectrum from m² = (9−D)M_s²/4 for D ≤ 9 and a massless spin-2 pole at D = 10, besides open-string singularities. In any unitary completion, other strings add with the same sign in the forward direction, so the colourless exchange grows at least like s^{(7+D)/8} up to logarithms (proved for D > 6 given generation at all levels; for D = 4, where it is s^{11/8}, up to an infrared estimate). If every further tower has four free flat directions and chiral projection holds, a graviton is present exactly when the number of towers grows as e^{√5πm/M_s} with the matching prefactor, and that prefactor is Newton's constant.

## Ratings

| | overall | novelty |
|---|---|---|
| EXCHANGE.md as written | 2.5 | 2.5 |
| EXCHANGE.md with B′ and the repaired C | 4 | 3.5 |
| both files together, repaired | 4.5 | 3.5 |

The set does not go above 4.5, because the new file no longer supplies a derivation of E.

**Best next step.** Prove B′ in full: all-level generation by the argument in S13, and the infrared estimate for D = 4. That gives one clean theorem without closed-string input, "gluon strings force colourless exchange with intercept above 1", worth about 5. To recover a *mass* bound, control the slope: for −T in a range where the smeared amplitude is positive, compare the growth exponents of the full amplitude and the tower at several T < 0. Positivity gives α_full ≥ α_tower only in the smeared sense, so an upper bound on m² would need an extra convexity or linearity assumption on the leading trajectory. State that assumption openly if it is used.
