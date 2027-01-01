# Readability report: main.pdf (17 pages), first reading

Readers: **A** = PhD student with QFT and some amplitudes; **B** = working amplitudes researcher.
Basis: `paper/main.tex` and all 17 pages rendered with PyMuPDF at 90 dpi (the Read tool could not open the PDF here). Text blocks stay inside the margins on every page; finer typography was not judged.
`l.N` is a tex line; backticked text after it is literal tex from that line.
Not judged: the content of cited works (in particular the Varchenko / Douai–Terao theorem, the Varchenko form determinant, the 2026 references) and the output of the ancillary scripts (not run).

## 0. Verdict

| | A | B |
|---|---|---|
| Human readable? | Abstract, introduction, §6, §8 yes. Sections 3–5 mostly not. | Yes, with effort. |
| Follows step by step? | No. | Mostly, with pencil work. |
| Score | 4/10 | 6.5/10 |

I found no step that I could show to break a theorem. One sentence is false as written (finding 8). The difficulty is compression, missing definitions and unannounced structure.

## 1. Findings, most important first

Findings 1–3 are places where the argument cannot simply be read off the page.

1. **Corollary 4.3 has no proof.** p.8 §4.1, l.271 `Consider a point of $s_I=x$ at which no other channel is an integer.` It is used three times in §5 and carries the removal of the massive poles.
   Fix, four lines: "Each channel has one side not containing c. If that side contains neither or exactly one of a, b, then I or its complement is one of the sets in the numerator of (4.3) (I is not special) and det F contains Γ(1+s_I)^{m_I}. If it contains both, the other side is {c}∪S (special) and det F contains Γ(1−s_I)^{−m_I}. All other factors are finite and non-zero since no other s_J is an integer. Now use the poles of Γ."

2. **Theorem 3.1, Step 1: the decisive sentence is missing and a needed step sits in brackets.** p.5 §3, l.160 `When the polarisations of the other legs vary, the vectors $(A_h)_h$ span all $D-2$ polarisations of $P$.`
   - Never said: take the residue of (2.1) at s_1B=0; only the slots inside B and at its ends survive, giving Σ_k r_k Σ_h A(1 in slot k, P^h) A_h = 0; independence of the A_h gives one relation per h. Without this the reader does not see why the A_h matter.
   - l.164 `(The bracket with $\eps_x\cdot\eps_y\neq0$ gives $p_x$ itself.)` is not an aside. On this locus p_x·p_y=0, so the vectors orthogonal to p_x, p_y modulo P, p_x span only D−4 dimensions; p_x and the second case supply the other two. Move it before "Together they span", and state p_x·p_y=0 and p_y·ε_x≠0.
   - l.164 `so the claim follows by induction`: needs that the three-point vertex maps the polarisations of the next leg one-to-one onto those of P. One line: the map is (non-zero multiple of the identity) + (nilpotent map built from p_x, ε_x).

3. **§5.6, n=5 is the hardest page.** p.11, l.390 `$F$ maps it to the vector $A_3(i,j,\cdot)\,F_4w$ of the same form.`
   - No displayed formula, F_4 undefined. A cannot follow this; display F·(A3 w) = A3 F_4 w and define F_4.
   - Not said: the A4^YM part of the residue of B sums over h to the residue of A^YM(1−2+3+4+5+), which is zero, so only Δ4 contributes. This is needed before l.392 `$\Delta_4$ needs equal helicities`.
   - Not said: n=5 uses from n=4 only that Δ4 has the form (5.2), nothing about c=0, so the induction is not circular. Say it; a reader will ask.
   - Also in n=4, l.384 `hence spin at least two`: add "invariance under rotations of the pair means the pair has spin zero".

4. **The relations assumed in Theorem 1.2 are never written down.** p.2, l.56 `the string monodromy relations with one $\alpha'>0$`. There is no equation for the monodromy relation, or the field-theory relations, for a general ordering. Only the one-leg form with particular r_k appears (l.137).
   Fix: display in §2 the one-leg relation and say "for every leg and every ordering of the others" (Lemma 4.1 shows this is enough).

5. **F_n(α') is not defined where the theorems use it.** p.1, l.47 `$A_n=F_n(\alpha')\,A_n^{\YM}$`. F is an (n−3)!-square matrix, A_n one amplitude; the sum over ρ appears only on p.7 (l.239). Formula (4.2) has no α' (α'=1 from l.211), so the α' dependence is never stated, yet l.242 writes `$F=1+O(\alpha'^2)$`.
   Fix: write the sum in Theorem 1.1 and add "F_n(α') is (4.2) with s_ij replaced by α's_ij".

6. **The abstract states the hypotheses inaccurately.** p.1.
   a. The Theorem 1.2 summary omits planarity: l.33 `string monodromy, absence of tachyons, Yang--Mills exchange at massless poles and soft growth fix all gluon trees`. Theorem 1.2 assumes (P), which includes planarity. Add "planar simple poles".
   b. Only (G1) is described (l.33 `is softer than that of spin two`). The bounds at complex z, (G2) and (G3), are absent, although §8 says complex growth cannot be dropped.
   c. Reflection, assumed in Theorem 1.1 (l.44), is not in the abstract, nor in "What is assumed" (l.61–71), which also skips the standing assumptions of l.82 (gauge invariance, cyclicity, normalisation of A_3).
   d. l.33 `follow one rule for all $n$`. Hypothesis (R) only asks l.91 `They follow one rule for all labels`, i.e. relabelling at fixed n. Equality across n is what Steps 1–2 of Theorem 3.1 prove. As written, the abstract assumes more than the theorem does.
   e. Neither abstract nor introduction says that the D=4 part of Theorem 1.2 (n≥5) rests on an exact computer rank (l.404 `as an exact computation of the rank shows`). Theorem 1.1 is unaffected.

7. **Step 2 is too compressed.** p.5, l.166 `At fixed $\sigma_i,\sigma_j,s_{ij}$ the momenta of $C$ and of $k$ can be varied separately. Hence both sides depend on these three variables only`. The argument is right but the reader has to build it, and `P'` (l.166 `legs $1,i,j,k,P'$`) is never defined.
   Suggested text: "Take generic n-point momenta. Choose a null k with 2k·(p_1+p_i+p_j) = −s_{1ij} and split P−k into two null momenta. Then s_{1B}=s_{1B'}=0, and s_{1k}, s_{jk} are still free. The n-point side does not depend on k, so the five-point side does not depend on them."

8. **§5.3 states something that §5.6 contradicts.** p.10, l.353 `has no poles in codimension one`. At n=4, D=4 the term (5.2) is a candidate Δ, and l.388 says of its pole `This has codimension one in four-point kinematics`. §5.3 is saved only by keeping s12≠0.
   Fix: "has no poles in codimension one away from the points where all invariants vanish".

9. **Appendix A uses undefined terms.** p.15, l.514 `whose two hard ends are both of type $q$`. "Type q" (the vertex end carries the vector q) is never defined, nor a_1, a_2 (l.522). p.14, l.508 `It attaches to $1$ and $2$ in a single vertex.` is asserted. A cannot follow; B can.

10. **Lemma 4.1, the last step of the induction.** p.7, l.229 `Take the weighted sum over the insertions of $i\ne y$ that belongs to one of the two relations of $i$.` I needed several readings.
    Rewrite: "Let ω_s be the weights of one relation of leg i ≠ y. Evaluate (4.1) on the orderings w_s with i in slot s, multiply by ω_s and sum over s. By (a) every term with x≠i vanishes, leaving t_i Σ_s ω_s D_iy(w_s)=0." Also l.214 `the functions $A$ on cyclic orderings`: in the proof they are unknowns of a linear system, and the soft limit acts on its coefficients only. Say so.

11. **A fact used without reference.** p.8, l.266 `In that cohomology the relations between logarithmic forms are homogeneous too`. Add the reason and a citation (the relations are spanned by the twisted differential of logarithmic forms, which is linear in s).

12. **No roadmap; §4 is a stack of lemmas before the reader knows their use.** p.6–9, l.209 `\section{Tools}`. The introduction gives the two halves and the idea but no section numbers and no statement of which lemma serves which theorem. Add §5 below as a short "Plan of the paper".

13. **Notation overloading.** Worst case: z is the boost parameter and the z_j are worldsheet positions inside one proof, p.8, l.289 `The integrand depends on $z$ through $\prod_j(1-tx_j)^{s_{2j}}$`. Rename the worldsheet coordinates (y_j). Full list in §4.

14. **Lemma 4.9 looks wrong at first sight.** p.9, l.330 `This matrix is invertible`. It is (n−3)!-square for n−1 legs, while n−1 on-shell legs have only (n−4)! independent orderings. It is invertible because P is off shell. Add "no BCJ relation reduces the basis because P²≠0".

15. **D≤10 is never explained.** p.2, l.56 `Let $4\le D\le10$`. I found no step of §5 that uses the upper bound. Say why it is there.

16. **Lemma 4.5, first paragraph.** p.8, l.289 `Each explicit $s_{2j}$ comes with a $dz_j$ that is not divided by a small difference, so it is compensated by a power of $t$.`
    Rewrite: "Each explicit s_2j = O(z) multiplies dz_j/z_2j with z_2j→1; dz_j carries a power of t=τ/|z|, which cancels the growth." Then display the limiting integrand once.

## 2. Section by section

| Section (page) | What it does | A | B | Where lost |
|---|---|---|---|---|
| Abstract (1) | States assumptions and result. | yes | yes | Finding 6. |
| §1 Introduction (1–3) | Theorems, idea, assumptions, earlier work. | yes; earlier work with effort | yes | A: the "idea" paragraph (l.59) uses B, F, Δ and "rotations of pairs" before definition. |
| §2.1–2.2 (3) | Conventions, (R), (P). | with effort | yes | A: l.91, (R) is phrased through u,v from p.4. |
| §2.3, Lemma 2.1 (3–4) | Boost, growth condition, region non-empty. | with effort | yes | Last sentence of (G), l.126. |
| §2.4 Prop 2.2 (4) | Both theories satisfy the hypotheses. | with effort | yes | Leans on results from pp.5, 8, 14. |
| §3 Thm 3.1 (4–6) | Coefficients must be trigonometric. | no (Steps 1, 2); yes (Steps 4–6) | with effort | Finding 2; Step 2. |
| §3 Prop 3.3 (6) | Excludes κ² not ≥0. | with effort | yes | Clean. |
| Lemma 4.1 (6–7) | One-leg relations suffice. | no | with effort | l.229. |
| §4.1 (7–8) | F, its facts, its determinant. | no | with effort | "critical values", "edges", "normal arrangement" unexplained. |
| §4.2 (8–9) | High-energy behaviour. | no | with effort | Lemma 4.5 first paragraph. |
| §4.3 Lemma 4.8 (9) | Channels are independent. | no | with effort | The s_ab=0 paragraph. |
| §4.4 Lemma 4.9 (9) | Extra 1/z for non-adjacent legs. | with effort | yes | Finding 14. |
| §5.1–5.3 (10) | Divide by F, remove all poles. | with effort | yes | Hartogs sentence. |
| §5.4 (10–11) | Δ is a Laurent polynomial, then rotation invariance. | with effort | yes | "Right half-plane", last sentence. |
| §5.5 (11) | Invariance forces Δ=0 for D≥5. | with effort | yes | n=4: symmetry of Y asserted. |
| §5.6 (11–12) | Same for D=4. | no | with effort | n=5. |
| §6 (12) | Assembles Theorem 1.1; double copy. | yes | yes | κ=0 branch asks the reader to re-run §5 with F=1. |
| §7 (12–13) | Finite spin implies planarity. | with effort | with effort | "arcs". |
| §8 (13–14) | What each hypothesis excludes. | yes | yes | |
| App. A (14–15) | O(z) growth of YM trees. | no | with effort | "type q". |
| App. B (15) | Computer checks. | yes | yes | |

## 3. Proofs, remaining steps

**T** = terse, filled from what is on the page. **M** = a definition, fact or citation is missing. **?** = could not judge. The items of §1 are not repeated. Steps not listed followed.

| Where | Line and quote | Kind | Missing step |
|---|---|---|---|
| Lemma 2.1, p.4 | l.117 `The remaining conditions are open.` | T | c_j, d_j are never tied to the construction: after the boost c_j = 2α q·p_j, d_j = 2α̃ q̃·p_j. E_n>0 because q·p_n<0 and the other q·p_j>0. |
| Prop 2.2, p.4 | l.137 `\hyp{G} is Lemma~\ref{lem:growth}` | T | That is (G1); (G2), (G3) hold for Yang–Mills because trees are rational in z. |
| Prop 2.2, p.4 | l.141 `near the origin and hence generically` | T | "after dividing by the common power of the momentum scale". |
| Thm 3.1, Step 1, p.5 | l.160 `The $r_k$ do not depend on the polarisations.` | T | The r_k must be finite with two independent on the locus: choose the GL(2) frame r=(1,0), r'=(0,1) on two adjacent slots inside B; the rest follow from u,v, regular there. |
| Step 4, p.5 | l.174 `Reflection and cyclicity show` | T | A(1,3,2,P)=A(P,2,3,1)=x_3, sign +1 at four points. |
| Step 5, p.5 | l.180 `it is $\pm\varphi(\tau)/\varphi(\sigma)$` | T | φ appears without being introduced: u=f(σ)g(τ), and u(σ,τ)u(τ,σ)=1 makes fg=±1; take φ=g. |
| Step 5, p.5 | l.180 `By relabelling,` | T | State the rule first: x_k is proportional to φ of s between leg 1 and the leg opposite to it. |
| Step 6, p.6 | l.189 `Consider four consecutive slots with legs $1$ to be inserted around legs with $\sigma=x,y,z$.` | T | Garbled. "Take four consecutive slots r_1..r_4, separated by three legs with s_1j = x, y, z." |
| Prop 3.3, p.6 | l.206 `Up to a common normalisation` | T | The two four-point amplitudes are asserted. |
| Lemma 4.1, p.6 | l.217 `takes $(\cos\kappa\Sigma,\sin(\kappa\Sigma)/\kappa)$ to $(1,\Sigma)$` | T | After Σ→εΣ the second component is divided by ε. |
| Lemma 4.1, p.7 | l.225 `Summation by parts turns the second relation of $k$ into` | T | The summation is not shown. |
| (F3), p.7 | l.246 `the shift multiplies the integrand` | T | The explicit factors in the forms shift too. |
| Prop 4.2, p.7 | l.256 `the theorem of Varchenko and of Douai and Terao` | ? | Imported theorem and its vocabulary. |
| Prop 4.2, p.8 | l.264 `have $\chi'=0$` | ? | This and the list of remaining edges are asserted. |
| Lemma 4.5, p.8 | l.291 `occurs with the total weight $(n-3)!$` | T | A binomial sum, not shown. I checked it; it holds. |
| Lemma 4.6, p.9 | l.298 `so $F$ is bounded by a power` | T | F^{-1} = adjugate / det F. Say it once. |
| Lemma 4.6, p.9 | l.300 `so $1/\det F$ is also bounded by a power` | T | The two Gamma arguments have imaginary parts of equal size, so the exponentials cancel. |
| Lemma 4.8, p.9 | l.315 `which has codimension at least two` | T | "so it cannot hold on a whole component of a hypersurface". J^c is not introduced. |
| Lemma 4.8, p.9 | l.317 `Apply the first case to $J'=\{a,b\}$` | T (B), M (A) | Means: rerun the rotation argument with J replaced by {a,b}. Say why the pair "on the other side of I" does not again have s=0 (two independent conditions for n≥5). The D=4 "neither branch" clause is not addressed. |
| §5.2, p.10 | l.341 `no other channel is constant there` | T | "so generically none is an integer", which is what Corollary 4.3 needs. |
| §5.3, p.10 | l.353 `by Hartogs' theorem` | T | The remaining possible singular sets have codimension two in a smooth variety. |
| §5.4, p.10 | l.359 `In the part of the strip that is added in this way (G2) holds as well.` | T | "If Lemma 4.6 needs a larger a, (G2) still holds there, and (G3) is used on the wider strip." |
| §5.4, p.11 | l.363 `on a connected manifold` | M | Which manifold, and why connected (irreducibility of the momentum variety). |
| §5.4, p.11 | l.365 `generate the group of rotations that fix $P$` | T | Asserted. |
| §5.5, p.11 | l.375 `This is false for generic $\eps_3,\eps_4$.` | T | R is injective with image of dimension D−2≥3. |
| §5.5, p.11 | l.377 `is symmetric in all legs` | T | One line from U(1) decoupling and BCJ. |
| §5.6 n=4, p.11 | l.384 `is totally symmetric` | T | Asserted for [12][34]/⟨12⟩⟨34⟩. |
| §5.6 n≥5, p.12 | l.400 `on which $\mathrm{GL}(3)$ acts transitively` | T | Say how: λ→λg, λ̃→g^{-1}λ̃. "Six rotations" = three for each pair. |
| Thm 1.1, p.12 | l.411 `the real and imaginary parts of the monodromy relation` | T | The A are complex; say "equivalent to the relation with both signs of the phase". |
| Thm 1.1, p.12 | l.413 `applies with $F=1$` | T | List what changes (Lemmas 4.5, 4.6 not needed). |
| Thm 1.1, p.12 | l.415 `because $F\ne1$` | T | Better: the string has massive poles, Yang–Mills has none. |
| Cor 6.1, p.12 | l.419 `with the relations that belong to $\mathcal S$` | T | Same α' as in the kernel. |
| Prop 7.1, p.13 | l.441 `with a null direction $q$` | T | The boost also needs q̃. |
| Prop 7.1, p.13 | l.441 `cut the cyclic order into arcs` | T | Which legs make up an arc, and why they lie in I, must be inferred. |
| Prop 7.1, p.13 | l.445 `Its determinant is a product of powers` | ? | Varchenko's determinant. |
| Cor 7.2, p.13 | l.449 `obey \hyp{G} if all their poles are planar` | T | Awkward. The third case also needs Lemma 4.1. |
| App. A, p.14–15 | l.516 `so the power of $z$ is at most` | T | The count checks out once "type q" is defined. |

Proposition 8.1 (p.14) followed. The sentences on the average of two strings before it (p.14) are numerical and not listed in App. B.

## 4. Symbols and terms

**Used before defined:** F and F A^YM (abstract, l.47; defined l.237). u, v (l.91; defined l.155). B and Δ (l.59; defined l.338, l.351). ⟨ij⟩, [ij] (l.97; λ only at l.382, the brackets never, nor their relation to s_ij in this metric). h in Σ_h (l.97), never defined.

**Never defined or only implicit:** general monodromy and field-theory relations; s_{1B} (l.91); P' (l.166); e_5, e_6 (l.206); P_I, P_J (l.313); J^c (l.315); F_4 (l.390); φ (l.180); "arc" (l.441); "type q", a_1, a_2 (l.514, l.522); "twisted top form", "critical values", "edges", "normal arrangement" (l.246–264).

**Clashes**

| Symbol | Meanings (tex lines) |
|---|---|
| z | boost parameter (103); worldsheet positions (235); both in 289 |
| a | half-plane bound (123); basis leg (211, 282); leg in Lemma 4.8 (313); fluctuation (512) |
| b | growth exponent (120); b_j (105); basis leg (211); value σ_3=b (180) |
| c | c_j (105); basis leg (211); σ_4=c (180); third leg (317); F^3 constant (384) |
| A | amplitude; gauge field (508) |
| B | F^{-1}A (338); block of legs (91, 160) |
| C | block (166); matrix (241); constant (289); exponent (441) |
| R | region (107, script); matrix (244); R(s) determinant (266); isomorphism (375) |
| V | V_n (214); V(τ,σ) (443); vertex (510) |
| D | dimension; D_xy (221) |
| J | complement/channel (310, 439); current (510) |
| Y | bound on the imaginary part (300); symmetric function (377) |
| e | σ_6=e (180); basis vectors e_5 (206); number of external ends (516) |
| m | s_I=−m (97); bi-adjoint m(ρ\|τ) (246); m_I (249); σ_4+σ_5 (180); leg in (4.2) (237); vertex count (516) |
| M | physical mass (47, 82); limit matrix (282); M_{0,n} (246); gravity amplitude M_n (419) |
| σ | ordering (122); σ_j=s_1j (154); integration domain (239) |
| τ | argument of u (174); ordering (246, 443); integration variable (289) |
| t | Mandelstam (206); t_j (219); scaling variable (289, 404) |
| u | coefficient u(σ,τ) (155); Mandelstam s_13 (206) |
| w | coordinate (113); ordering (221); solution (390); block (508) |
| α | coefficient (117, 506); ordering (323, 489); also α' |
| λ | λ_X (260); spinor (382); deformation parameter (489) |
| κ | monodromy constant (147); κ_T (282) |
| T | 2×2 matrix (158); leg subsets (282); run of legs (441) |
| k | slot (85); soft leg (219); integration variable (237); momentum (512); level (47) |
| K | integer shift (300); momentum (313, 400) |
| S | subsets (253); KLT kernel (419) |
| G | hypothesis (G); function G (392) |
| P′ | momentum leg (166); hypothesis (P′) (430) |
| ε | polarisation ε and small number ε (219, 266, 510), close in print |
| ⟨ , ⟩ | pairing (373); spinor bracket (386) |
| Σ_k | sum over s_1j (85); redefined for leg i (439) |

## 5. Logical order

```
(R) + reflection + (P massless) + D=10 -- Steps 1-7 --> Thm 3.1
Thm 3.1 + (P) --> Prop 3.3
Lemma 4.1                                   (one leg => all relations)
imported determinant theorem + (F1) --> Prop 4.2 --> Cor 4.3
App. A --> Lemma 4.4
(4.2), (4.3) --> Lemma 4.5 ;  (F3), (4.3) --> Lemma 4.6
Lemma 4.8, Lemma 4.9                        (independent)

Thm 1.2, induction on n:
  5.1 (F0, monodromy)                B = F^{-1}A
  5.2 (P, F1, Cor 4.3, Lemma 4.8)    no massive poles
  5.3 (induction, Cor 4.3, Hartogs)  massless poles = YM
  5.4 (G, 4.4, 4.5, 4.6; then 4.9)   (5.1) rotation invariance
  5.5 (D>=5)  |  5.6 (D=4: n=4 open -> n=5 closes it; n>=5 computer rank)

Thm 1.1:  kappa^2>0: 3.1 + 3.3 + 4.1 + Thm 1.2
          kappa=0:   3.1 + 4.1 + 5.2-5.5 rerun with F=1
```

The paper tells the two halves (p.1–2) and the idea of the second. The rest the reader reconstructs.
**Circularity:** none found. The forward references in Prop 2.2 do not use Prop 2.2. Closing n=4 with n=5 in D=4 uses only the four-point residue with the unknown c, not the statement being proved.

## 6. Prose and layout

| Where | Now | Suggested |
|---|---|---|
| p.4, l.126 | `The same holds for $A_n(2,1,\sigma,n)$ with $z$ replaced by $-z$, for the two null directions exchanged ($z\to1/z$), and for every relabelling.` | "We require the same (i) for A_n(2,1,σ,n) with z replaced by −z, (ii) with q and q̃ exchanged, (iii) for every relabelling." |
| p.3, l.91 | `In the latter case regular includes that there is no $0/0$` | "There we also require the limit to be independent of the direction of approach." |
| p.3, l.91 | (R) is one paragraph with several distinct requirements | Number them (two relations; s_ij only; relabelling; regularity) and define u, v first. |
| p.6, l.199 | `The relations at $n$ points are obtained from (R) at $n+2$ points.` | "Determining the n-point coefficients uses (R) at n+2 points." |
| p.9, l.310 | `On no component of $\{s_I=x\}$ (for a pair $I=\{i,j\}$ and $x=0$ in $D=4$: on neither branch) is $s_J$ constant.` | "Then s_J is not constant on any component of {s_I=x} (in D=4, for a pair and x=0: on either branch)." |
| p.7, l.239 | `where $\sigma$ is the domain in which the $n-3$ integrated $z$'s lie in $(0,1)$ in the order given by $\sigma$` | "the integral runs over 0<z_σ(1)<...<1". |
| p.10, l.338 | `Both $A$ and the rows of $F$ obey the monodromy relations` | Add "that is, F(σ,ρ) as a function of σ", and say B is labelled by ρ. |
| p.2, l.59 | `in each case a basis of orderings can be chosen that avoids them` | "for each massive channel we choose a basis in which det F is finite and non-zero there". |
| p.14, l.478 | `shows that four or five gluons are not enough` | "shows that (R) cannot be tested with fewer than six gluons". |
| p.5, l.158 | `The slots are cyclically ordered.` | Move before T is defined and give the reason (cyclicity). |

**Layout**
- p.1 and p.17 show the placeholders `[AUTHOR]` and `[Affiliation]`; the affiliation is almost alone on p.17.
- (R), (P), (G), (P′) are bold inline paragraphs, not numbered environments, and are hard to find again. (P) is run into the heading "2.2. Poles. Hypothesis (P)."
- End-of-proof boxes on p.12 and p.15 close section-long proofs that have no "Proof." opener (§5, App. A).

## 7. Abstract and introduction: honest and clear?

Largely honest. "What is assumed" (p.2) is unusually frank: strength of the counting rule, complexified kinematics, no tachyons, cubic vertex as input, D=10 assumed. The faults are those of finding 6.

## 8. What works well

- Theorem 1.1 is a clean dichotomy and appears on page 1.
- "The idea is to write A=FB" (p.2) is the best paragraph in the paper; A can follow it.
- The "What is assumed" list.
- Theorem 3.1 is cut into titled steps; Steps 4–6 read very well (the Plücker identity giving (3.5) in particular).
- The proof of Theorem 1.1 is short and clear.
- Proposition 3.3 and the "One arc" argument of Proposition 7.1 are tight and checkable.
- Table 1 with the following paragraph shows why each hypothesis is there.
- Limitations (Prop 8.1, open questions, third case of Cor 7.2) are stated plainly.
