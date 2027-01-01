# Which numbers may replace the zeta values?

Numerical checks: `python zeta_check.py`. Units: alpha' = 1. Conventions as in the gluon paper: s, t, u are 2 p_i.p_j in mostly-plus
metric, so s+t+u = 0, a particle of mass M^2 = m gives a pole at s = -m, and at that pole t = m(1-x)/2 with x = cos(angle).

**What is new and what is not.** Part (c) is known: finite spin and positivity at the lowest massive level select the string in this exponential form, for open
strings (2605.11084) and closed strings (2610.02124, 2606.19283; see also 2607.14230). Here only the hypotheses differ: arbitrary complex c_k,
meromorphy and finite order in place of a dispersion relation. The case T = {a, a+1, ...} of (a) is in 2210.12163, without the massless pole. We found no
earlier version of the general statement (a), of the residue formula, or of (b). Everything holds only within the exponential form: the mean of two strings with
level spacings 1 and sqrt 2 obeys (M), (S), (O) and is positive for D <= 10, and its masses do not form a semigroup.

## 1. Setting

Four gluons (open) and four gravitons (closed), with the usual supersymmetric prefactor taken out:

    A_open = F_open/(s t),      F_open(s,t) = exp sum_{k>=2} (-1)^k (c_k/k) (s^k + t^k - (s+t)^k)
    A_closed = F_closed/(s t u), F_closed(s,t) = exp( - sum_{k odd>=3} (2 c_k/k) (s^k + t^k + u^k) )

For the superstrings c_k = zeta(k). Here the c_k are arbitrary complex numbers and F is at first a formal power series.
We assume

- (M) F is the Taylor series at 0 of a meromorphic function on C^2. Its poles are simple, there is at least one, and they lie on
  s = -m, t = -m (open), or s, t, u = -m (closed), with m > 0. Let T be the set of these m.
- (S) finite spin: for each m in T the residue at s = -m is a polynomial in t.
- (O) finite order: for t in some open set there are N and circles |s| = r_j -> infinity on which |F(s,t)| <= exp(|s|^N).
- (P1) positivity at the lightest massive level M = min T only: the residue of A there is a non-zero constant times a sum of
  Gegenbauer polynomials of x (any dimension D >= 3) with coefficients >= 0. Only |r(x)| <= r(1) is used. It follows from positive norms:
  give legs 1, 2 one polarisation orthogonal to the scattering plane (D = 4: equal helicity) and legs 3, 4 its conjugate. The prefactor is then a power of s,
  constant on the pole, and Cauchy-Schwarz applies to the factorised residue.

The masses are not assumed to be integers, equally spaced, or commensurable. No monodromy relation is assumed.

## 2. Theorem Z

Assume (M) and (S).

(a) T = g T' where g > 0 and T' is a numerical semigroup (a set of positive integers closed under addition that contains all large
integers). For m in T, the residue of A at s = -m is a constant times

    open:    prod_a (t - m + a)              closed:  prod_a (a - t)(a - m + t)

where a runs over the elements of T with a - m not in T and a != m (the Apery set of T with respect to m, without 0). There are m/g - 1
of them, so the highest spin at each level is that of the string.

(b) Under (O) also, F is the finite product

    open:    F_g(s,t) prod_n (g n+s)(g n+t)/(g n (g n+s+t))
    closed:  F_g(s,t) prod_n (g n+s)(g n+t)(g n+u)/((g n-s)(g n-t)(g n-u))

over the positive integers n not in T', with F_g the string expression with 1/alpha' = g. All these functions do obey (M), (S), (O). So the
solutions correspond one to one to pairs (g, numerical semigroup). Without (O) the only further freedom is c_k -> c_k + delta_k (all k in
the open case, odd k in the closed case) from an entire g-periodic function.

(c) Under (P1) also, T = {g, 2g, 3g, ...}. With (O) all c_k are g^{-k} zeta(k).

In all cases c_k = sum_{m in T} m^{-k} up to the periodic freedom: the admissible numbers are values of the zeta functions of numerical semigroups.
So within the exponential form finite spin forces the masses to form a semigroup, and positivity at one level selects the string. For (c) finite spin at the
lowest level alone is enough; for (a) it is needed at all levels, since T = N u (N + sqrt 2) has a polynomial residue at level 1.

### Proof

**Global form.** Write log F_open = H(s) + H(t) - H(s+t), log F_closed = h(s) + h(t) + h(u) with h odd, near 0, where H, h have no linear
term. Then d_s d_t log F is a function of s+t only, -H''(s+t) or h''(u) (up to sign conventions). It is meromorphic on C^2, so H'' and h''
are meromorphic on C. H'(s) - H'(s+t) = d_s log F is single valued, and going round a pole of H'' in s with s+t away from all poles shows
that H'' has no residues. So H' is meromorphic. Near a generic point of a line s = s_0 the function F is (s-s_0)^nu times a unit, so H' has at
most simple poles with integer residue nu(s_0). Hence G = e^H is meromorphic on C and F = G(s)G(t)/G(s+t) everywhere. In the same way
F_closed = g(s)g(t)g(u), with g(-x) = 1/g(x).

**Divisors.** Open: F has order nu(s_0) along s = s_0 and -nu(s_0) along s+t = s_0. It has no poles along s+t = const, so nu <= 0, and by (M)
nu = -1 on -T and 0 elsewhere. So G has simple poles at -T and no zeros. Closed: nu >= -1, nu(-s_0) = -nu(s_0), and poles only on -T. So g has
simple poles at -T, simple zeros at +T, and nothing else.

**Semigroup.** Let m be in T. The residue of F at s = -m is, up to a constant, G(t)/G(t-m), or g(t)g(m-t). Its possible poles in t are at
t = -m' (and in the closed case also at the mirror points t = m + m'), with m' in T. At t = -m' the second factor vanishes exactly if m + m'
is in T, and then to first order. By (S) there is no pole. So T + T is contained in T.

**Zeros.** The zeros that remain are at t = m - a (closed: also t = a), for a in T with a - m not in T. The element a = m gives the zero at
t = 0 (closed: and t = m), which cancels the 1/t (closed: 1/(tu)) of A. So the residue of A is the stated product times e^{entire}. A
polynomial has finitely many zeros, so the set of a is finite, and then the entire factor is a constant.

**Commensurable.** For fixed m in T every class of R/mZ that meets T has a smallest element in T (T is discrete), and this element is an a
as above, or m. So T meets finitely many classes. If m' in T and m'/m were irrational the classes of k m' would be infinitely many. So T lies in
Q m, and since it meets finitely many classes mod m, the group it generates is gZ. A semigroup of positive integers with greatest common divisor 1
contains all large integers. The number of classes of gZ mod m is m/g, each is met, so there are m/g elements a including m. This is (a).

**(b).** Let F_T be the finite product in (b). In the open case G_T(s) = Gamma(1+s/g) prod (1 + s/(g n)) up to e^{linear}, which has simple poles
at -T and no zeros; in the closed case g_T = [Gamma(1+s/g)/Gamma(1-s/g)] prod (g n+s)/(g n-s). So F/F_T = e^{L}, L = k(s)+k(t)-k(s+t) (closed:
k(s)+k(t)+k(u), k odd), k entire. F_T obeys (S): the residue has no poles by the semigroup property, finitely many zeros, and is a ratio of
Gamma functions that differ by integers, so it is rational. For F the residue at s = -m gets the extra factor e^{k(t)-k(t-m)+const}. By (S) this
is a zero-free entire function that is rational, so constant, and k(t) - k(t-m) is constant for each m in T, hence also for g. So
k = linear + g-periodic, and the linear part drops out of L. Under (O), L is a polynomial in s for t in an open set: E = F/(G_T(s) G_T(t)) = e^{L}/G_T(s+t) is entire in s, and 1/G_T is entire of order 1, so
|E| <= exp(r^N') on the circles of (O). For the Nevanlinna characteristic, T(r_j, e^L) <= T(r_j, E) + T(r_j, G_T(.+t)) = O(r_j^N''). As e^{L} is entire
without zeros, the Borel-Caratheodory inequality on these circles makes L a polynomial. (Closed: the same with g_T, after clearing its poles by an entire function of order 1.) It is also g-periodic in s, so it is constant in s,
and its value at s = 0 is 0. So the periodic part p obeys p(s)+p(t) = p(s+t) for t in an open set, hence is linear, hence 0. (Closed: k odd, so
k(u) = -k(s+t), the same.)

**(c).** Let m = M = min T. All a in the product obey a > M. With t = M(1-x)/2 the residue of A is a constant times

    open: r(x) = prod_a (a - M/2 - M x/2),     closed: r(x) = prod_a ((a - M/2)^2 - M^2 x^2/4).

If the coefficients in Gegenbauer polynomials are >= 0, then |r(x)| <= |r(1)| for -1 <= x <= 1. But each open factor is positive and larger at
x = -1 (value a) than at x = 1 (value a - M), and each closed factor is larger at x = 0 than at x = 1. So there are no factors, M/g - 1 = 0, and T = gN. []

## 3. Remarks

1. **What each hypothesis does.** Without (S): change zeta(3) alone by delta. F_open is multiplied by exp(-delta s t u), masses, (M) and (O) survive,
   and the residue at s = -n is multiplied by exp(delta n^3 (1-x^2)/4). For delta < 0 this has positive Gegenbauer coefficients, so masses, positivity at
   every level and the relations of the string do not fix zeta(3); the spin is then infinite. Without (O): the periodic functions, e.g.
   p = c sin(2 pi x), g = 1, multiply F by exp(-4c sin(pi s) sin(pi t) sin(pi u)). All masses and residues are those of the string, and
   zeta(k) changes by delta_k = -(-1)^{(k-1)/2} c (2 pi)^k/(k-1)!. Any such change has limsup (k! |delta_k|)^{1/k} >= 2 pi g^{-1}, so with (M), (S) and the
   string masses no finite set of the zeta values can be changed. Without (P1): the semigroups. The simplest is {2,3,4,...}, the string without its first level.
2. The amplitudes in (b) behave for s -> infinity at fixed t as the string, up to a factor that depends on t only, and have the string's highest spin at every level
   that occurs, and still they are not physical. The missing levels are excluded by positivity, or by giving the spectrum: if T = gN is given, (M), (S), (O) already fix the string.
   With the string monodromy relations the even c_k are fixed, which fixes T, so then positivity is not needed for the open string.
3. **Why this form of F.** In the open case it is not only an ansatz: in planar maximally supersymmetric theory in four dimensions with a parity condition,
   consistency of the six-point amplitude gives exactly this form with free c_k (Sung; Huang et al.; Sheng). There Sung proves uniqueness of Veneziano from
   positivity and a forward dispersion relation; here these are replaced by finite spin, finite order and positivity at one level. With string monodromy only the odd c_k
   are free. In the closed case it follows in N=8
   supergravity from a six-point parity condition (2610.02124, all orders; 2607.14230, low orders).

## 4. Any number of gluons

**Corollary.** Let A be any family of gluon trees that obeys the disk monodromy relations for one alpha', hypothesis (P) and hypothesis (G) of the gluon paper. Then
A = F A^YM with the true zeta values. In particular in the families of all-multiplicity trees that Sung constructs (free odd zeta values, free commutator terms from five
points on, same monodromy relations, correct massless factorisation) only the string has a continuation that obeys (P) and (G). For alpha' > 0 this is a partial answer, under (G), to the question raised there
whether the modified trees can be extended to a massive spectrum. (Direct from Theorem 1.2.)

**All multiple zeta values occur (essentially standard).** Every multiple zeta value of weight w is a rational linear combination of Taylor coefficients of the entries of F_{w+3}.
Proof. It is an integral over the simplex 0 < y_1 < ... < y_w < 1 of a product of forms dy/y and dy/(1-y), absolutely convergent. Insert the Koba-Nielsen factor
prod |y_ij|^{s_ij}. The integral I(s) is analytic near s = 0 and I(0) is the multiple zeta value. The form is a class in the twisted cohomology, so I(s) = sum_rho
r_rho(s) F(id, rho) with r_rho rational functions with rational coefficients (the forms and the connection are defined over Q). Multiply by a common
denominator d(s) and take the terms of lowest degree of d on the left: d_low(s) I(0) = polynomial in s whose coefficients are rational combinations of Taylor coefficients of F.
Compare one monomial of d_low. []

So the conditions of Theorem 1.2 determine all multiple zeta values, those of weight w from at most w+3 gluons.
