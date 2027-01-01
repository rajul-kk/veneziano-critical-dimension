# Readability review of `paper/main_without_loop.tex` (28 pages)

Line numbers refer to the .tex file. Readers: **A** is an amplitudes expert with 20 minutes. **B** is a physics PhD student outside string theory who follows every step.

## Scores (out of 10)

| Part | A | B |
|---|---|---|
| Abstract | 5 | 3 |
| Introduction | 7 | 6 |
| 2 Setting and hypotheses | 8 | 6 |
| 3 Counting rule | 7 | 6 |
| 4 Tools | 7 | 4 |
| 5 Uniqueness for given monodromy | 7 | 5 |
| 6 Main theorem, double copies | 8 | 7 |
| 7 Trees with four legs | 6 | 5 |
| 8 Finite spin | 6 | 4 |
| 9 How strong | 8 | 8 |
| 10 Open questions | 7 | 7 |
| Appendix A | 6 | 4 |
| Appendix B | 5 | 3 |
| Appendix C | 8 | 7 |
| Overall | 7 | 5 |

## Answers to the six questions

1. **Abstract and introduction.** Both readers can say what is proved: Theorems 1.1 and 1.3 are clear as headline results. The abstract and "What is assumed" give the pole, reflection and growth conditions in words, but nothing ties them to the labels (P) and (G) before Theorem 1.1. Why it matters is stated in one weak sentence (line 39). The abstract is too dense: one block, about 300 words, hypotheses and results interleaved.
2. **Order and definitions.** Sections 1 to 6 follow well. Section 7 is self-contained. Sections 8 and 9 return to Theorem 1.1 after Section 7 without saying so. Symbols used before or without definition are in the tables below.
3. **Proofs.** Theorem 3.1 is well signposted by its steps. Section 5 is well organised but compressed in 5.4 to 5.6. The densest places are Lemma 4.8, Lemma 7.4 Steps 2 to 4, Proposition 8.1 and Appendix B.
4. **The cut.** It is clean. Compared with `main.tex`, the removed material leaves no dangling reference, no uncited or missing bibliography entry, no unsupported claim and no broken ending. Line 526 was rewritten correctly. The order of citation numbers breaks at [45], but it does so in `main.tex` too.
5. **Honesty statements.** They are mostly clear and consistent. Two points need repair: the gravity sentence in the abstract against line 526, and one numerical claim missing from Appendix C.
6. **Layout.** No text runs past the right margin. The pages opened show no broken display. Defect: the `[Author]` and `[Affiliation]` placeholders.

**Mathematical errors:** none noticed. This was a readability read, not a check of correctness.

## Must fix

| # | Line | Exact quote | Why it is hard | Replacement |
|---|---|---|---|---|
| M1 | 27–28 | `\author{[Author]}` / `\address{[Affiliation]}` | Placeholders are printed on pages 1 and 28. | Real name and affiliation (author to confirm). |
| M2 | 33 | `By the double copy the first theorem extends to gravitons.` | Line 526 says the statement `does not derive the graviton` and that the kernel is an input. The abstract claims more than the text. | `If gravity amplitudes are assumed to be a double copy, the first theorem also fixes their trees.` |
| M3 | 889 | `The proofs above are analytic, with two exceptions, each of which needs a rank at one point: the dimension of the orbit in Section~\ref{sec:d4}, computed exactly, and the ranks in Proposition~\ref{prop:rank}.` | Line 770 and Table 1 rest on a rank "found by numerical integration" (`sixpoint.py`). Appendix C does not list it, so the list of numerical claims looks incomplete. | `The proofs above are analytic, with two exceptions, each of which needs a rank at one point: the dimension of the orbit in Section~\ref{sec:d4}, computed exactly, and the ranks in Proposition~\ref{prop:rank}. Outside the proofs, one statement rests on numerics only: the rank $5$ for the average of two strings in Section~\ref{sec:rank}.` |
| M4 | 212 | `By (R3) we can choose the $\mathrm{GL}(2)$ frame such that the first two $r_k$ of the slots of $B$ are finite and independent. Then all $r_k$ are finite, because $u$ and $v$ are regular.` | This is in the proof behind Theorem 1.1. The reason given (R3) does not by itself give the choice of frame. | `We choose the $\mathrm{GL}(2)$ frame in which the first two $r_k$ of the slots of $B$ are the basis vectors of $\C^2$; by (R1) this is possible at generic points. By (R3) $u$ and $v$ are regular at generic points of $s_{1B}=0$, so all the other $r_k$ stay finite there.` (author to confirm) |

## Should fix

| # | Line | Exact quote | Why it is hard | Replacement |
|---|---|---|---|---|
| S1 | 33 | `We study colour-ordered tree amplitudes of gluons in ten dimensions for any number $n$ of legs, and prove two uniqueness theorems.` (whole abstract) | Too dense. `F`, `boosts` and `such states` are unexplained. | Text S1 below (author to confirm what to drop). |
| S2 | 39 | `In this paper we give a set of conditions on gluon amplitudes` | The paper does not say why the answer matters. Insert before this sentence. | `An answer says how much of string theory is forced by properties of the scattering amplitudes alone.` (author to confirm) |
| S3 | 62 | `that obey \hyp{P}, \hyp{G} and, for all $n$, the string monodromy relations with one $\alpha'>0$,` | Theorem 1.2 gives no pointer to (P) and (G). | `that obey the hypotheses \hyp{P} and \hyp{G} of Section~\ref{sec:setting} and, for all $n$, the string monodromy relations with one $\alpha'>0$,` |
| S4 | 100 | `Section~\ref{sec:rank} shows that at a given number of legs it is stronger than minimal rank.` | "Minimal rank" is defined only at line 773. | `Section~\ref{sec:rank} shows that at a given number of legs it is stronger than minimal rank, the condition that the orderings span at most $(n-3)!$ dimensions.` |
| S5 | 108 | `the critical dimension is not derived: $D=10$ is assumed.` | An expert asks why Theorem 1.1 needs $D=10$ when Theorem 1.2 holds for $4\le D\le10$. Remark 3.2 gives only "one reason". | `the critical dimension is not derived: $D=10$ is assumed. Theorem~\ref{thm:main} is stated there because Step~3 of Theorem~\ref{thm:phases} needs independent invariants and $F\,A^{\YM}$ is a superstring amplitude only for $D\le10$.` (author to confirm, in particular why $5\le D\le 9$ is not included) |
| S6 | 113 | `and the region $\mathcal R$, need a metric with more than one time direction.` | $\mathcal R$ is defined only at line 157. | `and the region of momenta used in the growth condition \hyp{G}, need a metric with more than one time direction.` |
| S7 | 127 | `$A_n(1,2,\dots,n)$ is multilinear in the polarisations and gauge invariant` | The symbols $\eps_i$ and $A_n^{\YM}$ are never introduced. Plain $\eps$ is also a small number in (H1) and Lemma 7.3. | `$A_n(1,2,\dots,n)$ is multilinear in the polarisations $\eps_i$ and gauge invariant ($A_n^{\YM}$ denotes the tree amplitude of Yang--Mills theory)` |
| S8 | 140 | `$s_{1B}=(p_1+P_B)^2$ and $B$ is a set of neighbouring legs` | $P_B$ is not defined. | `$s_{1B}=(p_1+P_B)^2$, $P_B$ is the total momentum of $B$, and $B$ is a set of neighbouring legs` |
| S9 | 245 | `By \hyp{R} the ratios of the $x_k$ are fixed, and \eqref{eq:uv} gives $x_1:x_2:x_3=u:-v:1$.` | The arguments of $u(\sigma,\tau)$ used next are never introduced, and the step from (3.2) to the ratios is skipped. | `By \hyp{R} we have $r\,x_1+r'x_2+r''x_3=0$, so \eqref{eq:uv} gives $x_1:x_2:x_3=u:-v:1$. Here $u=u(\sigma,\tau)$ with $\sigma=s_{12}$, $\tau=s_{13}$.` |
| S10 | 251 | `In $x_2$ it is $P$, with $s_{1P}=-\sigma_2-\sigma_3$, and by relabelling the rule holds there too:` | "The rule" must be read twice. | `In $x_2$ the opposite leg is $P$, with $s_{1P}=-\sigma_2-\sigma_3$. Relabelling the legs $2,3,P$ and using \hyp{R} (R2) shows that the same rule holds for $x_2$:` (author to confirm) |
| S11 | 277 | `By Theorem~\ref{thm:phases}, $\sin(\kappa s)A_4(1,2,3,4)=\sin(\kappa u)A_4(1,3,2,4)$.` | The reader does not see where this comes from. | `By Theorem~\ref{thm:phases}, eliminating the third ordering from the two relations gives $\sin(\kappa s)A_4(1,2,3,4)=\sin(\kappa u)A_4(1,3,2,4)$.` |
| S12 | 306 | `The $n-2$ functions $D_{xy}$ determine $A$ and obey \eqref{eq:soft}. So $\dim V_n\le(n-3)\,(n-4)!=(n-3)!$.` | It is not said why $n-2$ becomes $n-3$. | `The $n-2$ functions $D_{xy}$ with $x\ne y$ determine $A$, and \eqref{eq:soft} is one linear relation among them, so $n-3$ of them suffice. So $\dim V_n\le(n-3)\,(n-4)!=(n-3)!$.` |
| S13 | 407 | `If $K$ or $P_{J^c}-p_b$ is a single null momentum and $s_{ab}\neq0$, it would have to vanish, which has codimension at least two.` | Read twice: why must it vanish, and why both vectors? | `Note that $P_{J^c}-p_b=-(K+p_a+p_b)$ is then parallel to $p_a+p_b$ too, and that $p_a+p_b$ is not null if $s_{ab}\neq0$. So if $K$ or $P_{J^c}-p_b$ is a single null momentum, it has to vanish, which has codimension at least two.` |
| S14 | 451 | `(On the wider strip \hyp{G} still gives finite order.)` | "Wider strip" has not been mentioned. | `(If $a$ is enlarged, (G1)--(G3) still give finite order on the larger strip.)` (author to confirm) |
| S15 | 455 | `the variety of momenta and boosts, which is irreducible and hence connected` | Irreducibility is asserted without a reason, and the conclusion depends on it. | Add after it: `(the momenta can be built up two at a time, as in the paragraph before Lemma~\ref{lem:zero})` (author to confirm) |
| S16 | 457 | `Since boosts of this kind generate the group of rotations that fix $P$, we have shown:` | Skipped reason. | `The generators of these boosts, for all choices of $q,\tilde q$, span the Lie algebra of the rotations that fix $P$. So we have shown:` (author to confirm) |
| S17 | 494 | `Hence $G=[12][15]\,B(1^-,2^+,3^+,4^+,5^+)$ has no poles in codimension one.` | The reader must find alone why the other channels and the branches $\ang{12}=0$, $\ang{15}=0$ are harmless. | `All other channels have zero residue, and so do the branches $\ang{12}=0$ and $\ang{15}=0$. Hence $G=[12][15]\,B(1^-,2^+,3^+,4^+,5^+)$ has no poles in codimension one.` (author to confirm) |
| S18 | 540 | `In both the momenta and the null directions are real at $z=1$` | "Both" reads first as both legs or both directions. | `In both of them, \hyp{H} and \hyp{C}, the momenta and the null directions are real at $z=1$` |
| S19 | 582 | `It includes values of $P^2$ near the poles in the channel $\{i,j\}$, so the residues there vanish.` | $\Omega=0$ was shown for some $P^2$ only; the continuation is left to the reader. | `Since $\Omega=0$ for all momenta, by analytic continuation also near the poles in the channel $\{i,j\}$, the residues there vanish.` |
| S20 | 621 | `The poles in $b$ are in the channel $\{1,2\}$.` | The hypothesis of Lemma 7.3 is not checked aloud. | `The poles in $b$ are in the channel $\{1,2\}$, so $h$ has no poles in the channels $\{1,X\}$ and $\{2,X\}$, which separate $1$ from $2$.` |
| S21 | 629 | `This gives $\Psi=0$ at every integer $b$.` | The two cases ($b\le0$ with a pole, $b>0$ without) are folded into one bracket. | `For $b=-n\le0$ this gives $\bar Q=(-1)^\delta Q$. For positive integer $b$ there is no pole on the left, so $Q=\bar Q=0$. Hence $\Psi=0$ at every integer $b$.` |
| S22 | 657 | `The other cyclic order is the same statement with $X_1$ and $X_2$ exchanged; there we do the induction with $A(Z',g,X_1,Y)$ and $A(g,Z',X_1,Y)$ in the same way.` | Unclear what "the other cyclic order" is and which tree goes with which case. | `It remains to show $A(X_2,X_1,Y)=0$. Run the same induction on $d(X_2)$, with $A(Z',g,X_1,Y)$ if $X_2$ is made in the order $(Z',g)$ and with $A(g,Z',X_1,Y)$ if it is made in the order $(g,Z')$.` |
| S23 | 720 | `Hypothesis \hyp{P} asks that massive poles are planar.` | After Section 7 the paper goes back to Theorem 1.1 without saying so. | `We now return to Theorem~\ref{thm:main}. Hypothesis \hyp{P} asks that massive poles are planar.` |
| S24 | 737 | `So at generic points $\det V\neq0$ and $f=0$, unless the arc contains all of $I$ and $e^{2i\kappa m}=1$.` | The proof stops before stating the conclusion. | `So at generic points $\det V\neq0$ and $f=0$, unless the arc contains all of $I$ and $e^{2i\kappa m}=1$. Hence a non-zero residue needs the legs of $I$ to be neighbours, and $\kappa m/\pi\in\mathbb Z$.` |
| S25 | 41 | `The coefficients themselves are not assumed.` | Theorem 1.1 follows and uses the labels (P) and (G), which no sentence has yet tied to the conditions described in words. | `The coefficients themselves are not assumed. Besides this counting rule, \hyp{R}, we assume conditions on the poles, \hyp{P}, and on the growth under complexified boosts, \hyp{G}, and reflection symmetry. They are stated in Section~\ref{sec:setting}.` |
| S26 | 679 | `where in the last four rows the two legs of the channel are replaced by the exchanged state $V$. (In \eqref{eq:resW} these two are the other legs.)` | The parenthesis cannot be understood at first or second reading. | `where $V$ is the exchanged state. In the last four rows the channel is named by the two legs that $V$ replaces; in \eqref{eq:resW} these are the ``other legs'', and leg $1$ and $B$ form the other side.` |

### Text S1 (abstract)

```latex
We prove two uniqueness theorems for colour-ordered tree amplitudes of gluons in ten dimensions with any number of legs. The first assumes a counting rule: the insertions of one gluon into a fixed ordering of the others obey exactly two linear relations. Their coefficients are not assumed; they depend on the momentum invariants only, follow one rule for all labels and are regular where two channels meet. We also assume simple planar poles without tachyons, Yang--Mills exchange at massless poles, reflection symmetry, and growth under complexified boosts that is softer than spin two. Then the only solutions are Yang--Mills theory and the gluon trees of the open superstring. String monodromy, equally spaced levels and a single $\alpha'$ are conclusions. Neither supersymmetry nor positivity is used. The second theorem has no counting rule. It assumes factorisation with positive norms and no tachyons on the massive states made by gluons, falling Regge behaviour at any number of legs (with intercept below two for gluons), the monodromy relation of four gluons, and a high-energy condition on trees of two gluons and two states made by gluons. Under the other assumptions this condition is equivalent to the string relations for those trees. Then all monodromy relations follow for every $n$, and the gluon trees are again $F A^{\rm YM}$. A key step, valid for $4\le D\le10$, is that string monodromy, with the pole and growth conditions, fixes all gluon trees. Several algebraic steps are checked in Lean.
```

This drops the double copy sentence (so M2 is then moot), the crossing-time reading and the sentence on excluded amplitudes.

## Optional

| # | Line | Quote | Why | Replacement |
|---|---|---|---|---|
| O1 | 59 | `over the legs before slot $k$` | "Slot" is defined at line 130. | `over the legs before the $k$-th place of leg $1$` |
| O2 | 85 | `a function of finite order without poles` | "Finite order" is defined at line 176. | `a function of at most exponential-of-a-power growth, without poles` |
| O3 | 191 | `For the string, $F=1+O(\alpha'^2)$.` | $F$ is defined at line 314. | `For the string, $F=1+O(\alpha'^2)$, where $F$ is the matrix \eqref{eq:F}.` |
| O4 | 237 | `$2p_k\cdot(p_1+p_i+p_j)=-s_{1ij}$` | $s_{1ij}$ is read from $s_I$ only by analogy. | `$2p_k\cdot(p_1+p_i+p_j)=-s_{\{1,i,j\}}$` |
| O5 | 260 | `The Pl\"ucker identity for four vectors in $\C^2$ is then` | The identity is not written. | `The Pl\"ucker identity $\det(r_1,r_3)\det(r_2,r_4)=\det(r_1,r_2)\det(r_3,r_4)+\det(r_1,r_4)\det(r_2,r_3)$ is then` |
| O6 | 277 | `$u=s_{13}$` | $u$ is also the coefficient in (3.2). | Rename to $s_{13}$ throughout this proof. |
| O7 | 292 | `let $D_{xy}(w)$ be the sum of $A$` | $D$ is also the dimension. | Rename to $E_{xy}$ (also in the lines that follow). |
| O8 | 370 | `$\kappa_T=-\sum s_{ij}$` | $\kappa$ was fixed to $\pi$ just before. | Rename to $\nu_T$. |
| O9 | 381 | `up to integer powers of $\tau$ matched by explicit factors of $z$` | Read twice. | `up to extra powers $\tau^k$, each of which comes with a compensating factor $z^k$ from the forms` (author to confirm) |
| O10 | 450 | `With Lemma~\ref{lem:growth}, $\Delta(1,2,\sigma,n)=O(z^{b'})$ with $b'<2$.` | $b'$ is not given. | `With Lemma~\ref{lem:growth}, $\Delta(1,2,\sigma,n)=O(z^{b'})$ with $b'=\max(b+s_{12},1)<2$.` |
| O11 | 465 | `\Delta=\ang{\eps_1,R\eps_3}\,g ,` | The bracket is also the spinor product. | Write `\Delta=(\eps_1\cdot R\eps_3)\,g`, and the same for $R'$ (line 467). |
| O12 | 584 | `In Lemma~\ref{lem:four} they are at integers because $X$ is good` | "Good" is defined at line 598. | `In Lemma~\ref{lem:four} they are at integers because of a property of $X$ defined there` |
| O13 | 611 | `be the states at level $n$` | $n$ is also the number of legs. | Use $N$ for the level in Step 1 and (7.3). |
| O14 | 744 | `If $\kappa=0$ and all poles are planar, it applies as well.` | Say what is left over. | `If $\kappa=0$ and all poles are planar, it applies as well. Otherwise we are in the third case.` |
| O15 | 835 | `Finitely many are enough, and $N_0$ is their number.` | "Many" of what? | `Finitely many partial integrations are enough, and $N_0$ is their number.` |
| O16 | 869 | `its library Mathlib (v4.37.1)` | 4.37.1 looks like a Lean version, not a Mathlib one. | `Lean~4 (v4.37.1) with its library Mathlib` (author to confirm) |
| O17 | 889 | `Lemma~\ref{lem:oneleg} and Section~\ref{sec:tower} are attached` | `falloff.py` checks Appendix B. | `Lemma~\ref{lem:oneleg}, Section~\ref{sec:tower} and Appendix~\ref{app:tower} are attached` |
| O18 | many | $m$, $b$, $Y$, $h$, $\phi$/$\varphi$, $u$ | Each has two or more meanings (for example $Y$ is a state, a bound on $\lvert\Ima z\rvert$ and $\Delta/s_{13}$). | Rename $Y$ at lines 392 and 469 first. |
| O19 | bibliography | references [45] onward | Numbers do not follow the order of first citation. | Reorder the `\bibitem` entries. |
| O20 | 836 | `In $\|\arg x\|\le\pi/2-\eta$ the function` | $\eta$ is not introduced here, means something else at line 167 and is reused at line 851. | `For every $\eta>0$, in $\|\arg x\|\le\pi/2-\eta$ the function` |
| O21 | 798 | `The boosted momenta are $p_2=z\alpha q+O(1)$` | $\alpha$ was defined only inside the proof of Lemma 2.1. | `The boosted momenta are $p_2=z\alpha q+O(1)$, with $\alpha\ne0$ a constant,` (author to confirm) |
| O22 | 367 | `that the hard line through the adjacent legs $1$ and $2$ has intercept one` | \"Hard line\" and \"intercept\" are used without explanation. | `that the chain of propagators joining the adjacent legs $1$ and $2$, which carries the large momentum, grows like $z$` (author to confirm) |
