# Readability review: Section 10 (one loop) and the introduction

Read: abstract, introduction, Section 10 (pdf pp. 23-26, source l.795-893); rest skimmed. No reviewed file edited.

**Scores.** Section 10: **5/10**. Introduction: **8/10**. Abstract (not scored): clear but dense.

**What reads well.** The introduction's two "idea" paragraphs and "What is assumed". In Section 10 the hedges work: "The two main theorems do not depend on it", "We do not derive them from the trees", "It is standard, but we do not prove it", "no lower bound on gravity alone", and the closing paragraph's "It does not show that a closed string of a given mass exists". Gravity is not presented as derived. But the two most quotable sentences drop their assumptions (S8). The proof of Prop. 10.2 is short and followable.

**Proved / assumed.** Prop. 10.1 is proved (c = 9 inherited, said after the proof). Prop. 10.2 rests on (a), (b); "closed string", "spin two" and the coupling formula are part of (b), not output. Prop. 10.3 rests on Regge behaviour, and also uses unitarity (a) and the J = b sqrt(s)/2 approximation, which its statement does not say.

## Fit with the paper

- **Preparation:** thin. One sentence in the plan of the paper; "What is assumed" covers only the theorems. Add there: "Section 10 uses further assumptions, stated in it; the theorems do not."
- **Placement:** the end is the right region, but it should come before the open questions (O1).
- **Style:** matches (short sentences, explicit hedges), but is more compressed, with more outside jargon.
- **Distraction:** little, since it says the theorems do not depend on it.
- **Abstract:** mention it in one sentence (S9).
- **Consistency:** "Unitarity is not used beyond factorisation on massless poles" and "stated without reference to a worldsheet" are about the theorems and are fine in context. Prop. 10.1 is a tree statement under a one-loop title; acceptable, since it feeds the loop.

## Must fix

| # | Quote | Why it is hard | Replacement |
|---|---|---|---|
| M1 | "Assumption (b) can be dropped if one asks for less." | Sounds as if nothing replaces (b). Prop. 10.3 needs a new assumption (Regge behaviour of the loop) and still needs (a). | "One can do without (b) and obtain a weaker statement. We keep the unitarity of (a) and assume instead the Regge behaviour described below." (author to confirm which part of (a) is used) |
| M2 | "the imaginary part $\operatorname{Im}\tilde A(s,b)$" | Neither A nor A-tilde is defined: which colour-stripped four-point amplitude, what normalisation, which transform. The exponents in Prop. 10.3 depend on it. | "Let $A(s,T)$ be the order-$g^4$ amplitude for this process, and $\tilde A(s,b)=\int\frac{d^2q}{(2\pi)^2}e^{iq\cdot b}A(s,-q^2)$ its transform to impact parameter." (Author to confirm normalisation, including any factor 1/s.) |
| M3 | "In the closed channel the character of $\mathcal V$ without fermion sign becomes a continuum, because" (10.3) | The left side of (10.3) is not the character. A modular factor is missing, so "because" cannot be checked. | "Without fermion sign, $Z_0(t)=\sqrt t\,e^{5\pi t/8}(1-e^{-\pi t})\,M(1/t)$, where $M(t)=e^{\pi t/8}\prod_{r\ge1/2}(1+x^r)\prod_{n\ge1}(1-x^n)^{-1}$ obeys $M(t)=\sqrt t\,M(1/t)$. The factor $M(1/t)$ is a sum over closed states, and the rest is a continuum:" (I checked this identity and that it gives $\alpha'm^2=\frac54+2p^2$.) |
| M4 | "Let $h$ run over the internal weights of all bosonic towers in the loop, with multiplicity." | "Internal weight" and "tower" are not defined. Read literally, each tower gives one exponential in (10.1), but the gluon tower gives the whole product $Z_0$. Also $h$, $t$ (a Mandelstam variable in Section 3) and the 3/8 are unexplained, and the second equality is the real assumption. | "Factor out the oscillators $A^i,B^i$; what is left is the internal space, $\mathcal V$ for the gluon tower. Let $Z(t)=\sum_he^{-2\pi t(h-3/8)}$, where $h$ runs over the weights of all internal states of the bosonic open strings (3/8 = 9/24). We assume that $Z$ has a closed-channel expansion with non-negative coefficients," (author to confirm the definition). |
| M5 | "Remove the longitudinal modes along a null vector [51,52]. Then $\mathcal H$ is ... $\otimes\,\mathcal V$." | "Remove" suggests $\mathcal H$ has no longitudinal states, yet $\mathcal V$ is exactly those. A reader also cannot see where central charge 9 comes from. | "Following [51,52], split the oscillators along a null vector. The physical states are the transverse ones, built with two bosons $A^i$ and two fermions $B^i$, times the longitudinal ones, which form $\mathcal V$. Here $\mathcal V$ is the vacuum module of the $\mathcal N=1$ superconformal algebra with central charge $9=\frac32(10-4)$." (Author to confirm the identification of $\mathcal V$ and this formula; the paper gives neither.) |

## Should fix

| # | Quote | Why it is hard | Replacement |
|---|---|---|---|
| S2 | "Let $T$ be the square of the momentum transferred between the pairs." | Section 2 puts poles at $s_I=-M^2$; here they are at $T=+m^2$. The sign switch is silent. | "Let $T=-(p_1+p_2)^2$, so that a state of mass $m$ gives a pole at $T=m^2$." |
| S3 | "*The space $\mathcal H$.*" (start of proof of 10.1) | The goal is not said; $\mathcal W\subset\mathcal H$ is never stated; $\mathcal W^\perp$ appears unannounced. | "Trees of the superstring factorise on physical states, and four-dimensional momenta and polarisations excite only $X^\mu,\psi^\mu$, so $\mathcal W\subset\mathcal H$ (author to confirm). We show that no state of $\mathcal H$ is orthogonal to $\mathcal W$." |
| S5 | Cases "$q=1$" to "$q\ge3$"; "By parity we may take $q\ge0$." | "Parity" clashes with fermion parity; $q=1$ gives no reason for the vacuum; the contradiction in $q=2,3$ is implicit. | "A reflection of the transverse plane changes the sign of $q$, so take $q\ge0$." "$q=1$: $\mathcal G_rw=0$ for all $r>0$, so $w$ is the vacuum." "$q=2$: ... even fermion parity, but $\mathcal H$ has only odd." "$q\ge3$: ... $\mathcal G_{-3/2}w=0$, but $\lVert\mathcal G_{-3/2}w\rVert^2=6$ for the vacuum." |
| S7 | "Let $F_n(s)$ be the forward sum over pairs with weight $(k^2)^n$." | $F_n$ is the disk-integral matrix, named in the first paragraph of the section. | Rename to $M_n(s)$ throughout the proof of 10.3(i). |
| S8 | "So there are two possibilities." and "So gluons without a common colour must exchange something that grows faster with energy, and reaches further" | Both drop their assumptions and may be quoted alone, the first with $1.2\cdot10^{16}$ GeV; an exchange does not "grow". | "So, under (a) and (b), there are two possibilities." and "So, if the loop has Regge behaviour, the amplitude for gluons without a common colour grows faster with energy, and reaches larger impact parameter, than exchange of open strings allows." |
| S9 | Abstract (silent on Section 10) | The section gives a reader of the abstract a surprise, including a bound on closed-string couplings. One sentence in the introduction's plan is all the preparation. | Add to the abstract: "We also note consequences at one loop in four dimensions, partly under further assumptions." Do not quote the bound there. |

## Optional

| # | Quote | Why | Replacement |
|---|---|---|---|
| O1 | Section 10 follows "9.3 Open questions" | The paper seems to end, then restarts. | Move "Open questions" after Section 10 as a short last section. |
| O2 | "We know their paper from its abstract only." | Unusual in print; reader cannot tell whether 10.1 is new. Keep the honesty, or read the paper. | "According to its abstract, [50] generates all physical states ... We give a short proof for our case." |
| O3 | "$\mathbf L_m$ ... $\mathcal L_m$ ... $\mathbf G$ ... $\mathcal G$" ; "So $\mathcal A$ contains $\mathcal L_m$." | Bold and calligraphic are easy to confuse; one subtraction is hidden. | "Subtracting from $\mathbf L_m$ its parts in $A$ and $R$ leaves $\mathcal L_m$, so $\mathcal A$ contains it." |
| O4 | "in the mean over $s$" ; "with a weight $e^{ik\cdot y}$" | Both undefined at first use. | "after averaging over an interval of $s$" (author to say which); "a weight $e^{ik\cdot y}$, with $y$ a transverse vector". |
| O5 | "in the approximation $J=b\sqrt s/2$ for the partial waves" | Trailing clause; unclear what it qualifies. | "We identify the partial wave $J$ with $b=2J/\sqrt s$. In this approximation ..." and repeat it in Prop. 10.3. |
| O6 | "(ii) The transform ..." proved before (i); "The saddle lies below it." | Order unannounced; reason for $\xi<\sqrt3/2$ left implicit. | "We prove (ii) first." "The saddle lies below it because $\xi^2<\frac34$." |
| O7 | "$\kappa^2=8\pi G_{\rm N}$" ; "$g^2/4\pi=0.022$" | $\kappa$ already means the monodromy constant; 0.022 has no source. | Say "from here on $\kappa$ is a gravitational coupling"; say where 0.022 comes from. |
| O8 | "That the non-planar loop has such a cut below the critical dimension goes back to Lovelace" | Heavy opening. | "Lovelace [56] already found such a cut in the non-planar loop below the critical dimension." |
| O9 | "Separately from the growth along the real axis, the growth of the amplitude is also bounded at complex values" (What is assumed) | Clumsy. | "We also bound the growth at complex values of the boost parameter, not only along the real axis." |
| O10 | "This condition can be read as a crossing time along the string and is, given the rest, equivalent to" (abstract) | Read twice. | "One can read this condition as a crossing time along the string. Given the other assumptions, it is equivalent to ..." |
| O11 | "The first result is a proof. The other two need further assumptions" | A result is not a proof, and the three results are never named. | "There are three results: the states in the tower (proved), a lower bound on closed-string couplings, and a lower bound on growth with energy. The last two need further assumptions, which we state." |
| O12 | "By a double residue, a state of $\mathcal W$ that emits a gluon on its mass shell gives a state of $\mathcal W$." | Must be read twice. | "If a state of $\mathcal W$ emits an on-shell gluon, the state left over appears on a further pole of the same trees, so it is also in $\mathcal W$." |
| O13 | "the same proof, with 0.498 in place of $\frac12$, gives $c=0.0020$" | One cannot tell what to replace or why. | "replace $\frac12$ by 0.498 in the proof, that is, multiply (10.1) by $e^{0.246\pi/t}$ instead of $e^{\pi/4t}$. The new weights are then at most the square of this factor, and $c=0.0020$." (author to confirm) |
| O14 | "obey hypotheses (R), (P), (G) and reflection" (Thm 1.1) | (R) is never tied in the introduction to the "counting rule". | "obey the counting rule (R), the pole condition (P), the growth condition (G) and reflection, all stated in Section 2." |
| O15 | "It is a Regge cut with $\alpha(T)=2+\frac12(\ldots)$" | The exponent 11/8 used later is never named. | Add "so $\alpha(0)=\frac{11}8$." |

## Layout

Recompiled into a scratch directory: no overfull boxes, no undefined references; no "??" in main.pdf. (10.3) fills the line and crowds its number but is acceptable; it could be split before $\rho(p)$. The long tensor product in "The space $\mathcal H$" would look better displayed.
