# Critical dimension of the Veneziano amplitude with massive external scalars

Amplitude A = Γ(m²−s)Γ(m²−t)/Γ(2m²−s−t), poles at s = m²+n, −1 ≤ m² ≤ 1/3, units α' = 1. D_c(m²) is the largest D
for which every partial-wave coefficient of every residue is nonnegative (four-point positivity only).

![Critical dimension and binding level](critical_dimension.png)

## Formula

b = (1+m²)/2, a_n = (n+3)/2 − 3b, d = D−1. Up to a positive factor R_n(x) = ∏_{k=1..n}(a_n x + b + k − (n+1)/2).

D_c(m²) = min(D2, D3, D4, D5), where D_n is where the level-n scalar coefficient first vanishes:

- D2 = 1 + (2−3m²)² / (−m²(2+m²)) for m² < 0, otherwise no bound
- D3 = 1 + 27(1−m²)/(3+m²)
- D4−1 = smaller root of (b²−1/4)(b²−9/4) d(d+2) + (6b²−5/2) a_4² (d+2) + 3a_4⁴ = 0 (used for m² < 0)
- D5−1 = smaller root of (1−b²)(4−b²) d(d+2) + (10b²−15) a_5² (d+2) + 15a_5⁴ = 0

| m² range | binding scalar |
|---|---|
| −1 to −0.522155 | level 2 |
| −0.522155 to −0.515763 | level 4 |
| −0.515763 to −0.388368 | level 5 |
| −0.388368 to 1/3 | level 3 |

Values: D_c(−1) = 26, D_c(0) = 10, D_c(1/3) = 32/5.

## Status of each claim

| Claim | Status |
|---|---|
| D_c ≤ min(D2..D5) | proven: a scalar coefficient is negative just above the bound, and a violation at D persists at every higher D (positivity at D implies positivity at every lower D) |
| all coefficients ≥ 0 at D ≤ min(D2..D5), all m² in the range, levels n ≤ 60 | proven by exact rational arithmetic (`certify.py`) |
| the same for every level and spin | proven, computer-assisted ([PROOF.md](PROOF.md), `alllevels.py`); no outside review; re-checked with separate code, see [RESULTS.md](RESULTS.md) |

m² = −1 (arXiv:2608.25183) and m² = 0 (from arXiv:2502.20372, the residue being the type-I one times 1+x) were known.

## Prior work and what is left

| Piece | Where it already is |
|---|---|
| D_c(m²) numerically, 4% accuracy, 50 levels (about 6.3 at m² = 1/3); a scalar sets the bound | arXiv:2201.12331 |
| D2 | zero of c_{2,0} in arXiv:2201.12331 eq. 42 at q = 1 |
| D3, as D = (30−26m²)/(3+m²) | zero of eq. 144 in arXiv:2609.28617 |
| all-level positivity in part of the (m², D) plane | arXiv:2409.09561 |
| the recurrence, positive bulk and finite strip strategy at m² = −1 | arXiv:2608.25183 |
| D4 and D5 taking over between m² = −0.522 and −0.388; the four-branch formula; the all-mass, all-level proof | not found in the papers read (search not exhaustive) |

All results, including the general criterion (`criterion/`) and the six-particle one (`multiparticle/`), are stated in [RESULTS.md](RESULTS.md). [GRH_NOTE.md](GRH_NOTE.md) discusses in plain words whether the 2026 proofs of the generalised Riemann hypothesis can help here.

**Physical limit.** arXiv:2609.28617 tests the n-point version of these amplitudes at arbitrary intercept and finds that
only m² = −1 (the bosonic string) passes all its multi-particle tests. For other m² this D_c is a necessary four-point
condition, not evidence for a consistent theory.

How the certificate for levels ≤ 60 works: outside 0.235 < b < 0.31 each coefficient, a polynomial in b, is shown ≥ 0 at D = D_c by
Bernstein coefficients. Inside, it is evaluated on chords in b lying slightly above D_c (certified: the binding scalar
is ≤ 0 there), and every coefficient except the four scalars is ≥ 0. Going down from
the chord to D_c: Gegenbauer polynomials expand positively in those of lower index, so a coefficient (n, j) at lower D is
a positive combination of the (n, j' ≥ j) at the chord. For j ≥ 1, and for every level other than 2 to 5, all of those are
certified. The four scalars follow from their closed forms: the leading coefficient in d is positive (level 3: the
expression is linear and decreasing), so each is ≥ 0 up to its smaller root.

## The hypergeometric family

The amplitude of arXiv:2409.09561 has a second parameter r (r = 0 is this one). For −1 ≤ m² ≤ 1/3 and
−(1+m²)/2 ≤ r ≤ (1−m²)/2, positivity at every level is equivalent to positivity of levels 1 to 12, and on two lines D_c is explicit.
Theorem, proof and map: [HYPERGEOMETRIC.md](HYPERGEOMETRIC.md), `hyper.py`.

## Dark-energy side (reproduction, not new physics)

`quintessence.py`: flat universe, V ∝ exp(−λφ), field frozen early; DESI DR2 BAO + compressed CMB prior
(arXiv:2503.14738, A1-A2) + one supernova set. Profile likelihood in λ, flat prior λ ≥ 0 for the 95% limit.

| Supernovae | best λ (68%) | Δχ² at λ = 0 | Δχ² at λ = √2 | λ 95% upper limit |
|---|---|---|---|---|
| none | 0 (< 0.71) | 0 | 17.2 | 0.89 |
| Pantheon+ | 0.61 (0.37-0.78) | 2.4 | 47.9 | 0.84 |
| Union3 | 0.79 (0.54-0.97) | 3.5 | 19.5 | 1.04 |
| DES-Y5 | 0.82 (0.67-0.95) | 8.6 | 35.4 | 1.01 |
| DES-Dovekie | 0.66 (0.46-0.81) | 3.7 | 52.6 | 0.86 |

arXiv:2504.04226 (same BAO and DES-Y5 data, MCMC) has λ = 0.698 +0.173 −0.202, against 0.82 (0.67-0.95) here: the
intervals overlap, but this fit sits higher with a narrower band. Curvature and couplings are not tested here; that paper
includes curvature, and arXiv:2509.15091 finds a momentum coupling to dark matter can reopen λ ≥ √2. Approximations here: compressed CMB, fitting formula
for z*, θ* calibrated to the Planck 2018 mean cosmology.

## Run

    pip install python-flint mpmath numpy scipy numba matplotlib

    python dc.py; python alllevels.py 0 200; python certify.py 1 60; python check.py audit; python check.py gamma; python plot.py
    python hyper.py lines; python hyper.py check; python hyper.py cover 4
    python hyper.py dc -1/3 1/4
    python quintessence.py DOV

Data for `data/` (not in the repository): github.com/CobayaSampler `bao_data` (desi_bao_dr2) and `sn_data` (PantheonPlus as pp.dat/pp.cov, Union3,
DESY5, DES-Dovekie).

## Use of AI

This project used Claude Opus 5.6. The internal reviews cited in the notes were done by AI models, not by people.

## Licence

[BSD 3-Clause](LICENSE).
