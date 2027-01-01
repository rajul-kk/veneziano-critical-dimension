"""Six points: falloff of all five slots of leg 1 with rotated contours, two different slopes. Usage: python fall6.py"""
import numpy as np
# y_2=inf, y_3=0, y_4=exp(-w4-w5), y_5=exp(-w5), y_6=1; s_3j = c_j z + b_j; common factor PT(2,1,3,4,5,6)
C4, C5 = 1.0, 1.6                                      # partial sums = slopes of X[34], X[345]
s23 = 2.6
s = dict(s12=.35, s13=.45, s14=-.25, s15=.2, s45=.55, s56=.65, s46=-.3)
s['s16'] = -s['s12'] - s['s13'] - s['s14'] - s['s15']
s123 = s23 + s['s12'] + s['s13']
s['s46'] = s123 - s['s45'] - s['s56']                  # s_456 = s_123
xg, wg = np.polynomial.legendre.leggauss(60)


def unit(p0, p1):                                      # nodes on (0,1) clustered at both ends
    u, w = (xg + 1) / 2, wg / 2
    f = lambda x: x ** p0
    x = u ** p0 / (u ** p0 + (1 - u) ** p1)
    d = (p0 * u ** (p0 - 1) * (1 - u) ** p1 + p1 * u ** p0 * (1 - u) ** (p1 - 1)) / (u ** p0 + (1 - u) ** p1) ** 2
    y = (1 - u) ** p1 / (u ** p0 + (1 - u) ** p1)
    return x, y, w * d


X, Xc, WX = unit(7, 7)


def amp(slot, z):
    """w_b = r_b * conj(phase) ; total r = rho/|z|, split v"""
    ph = np.exp(-1j * np.angle(z)); az = abs(z)
    # rho in (0, inf): rho = 30 * x
    tot = 0
    rho = 60 * X[:, None]; wr = 60 * WX[:, None]
    f4, f5 = X[None, :], Xc[None, :]                   # w4 = rho f4, w5 = rho f5
    w4, w5 = rho * f4 / az * ph, rho * f5 / az * ph
    jac = wr * WX[None, :] * rho * (ph / az) ** 2
    d45, d56, d46 = -np.expm1(-w4), -np.expm1(-w5), -np.expm1(-w4 - w5)   # y5-y4 = y5*d45, 1-y5, 1-y4
    b34, b35 = .3, .4                                  # constant parts
    # y4^{s34} y5^{s35} = exp(-w4 s34 - w5 (s34+s35)), slopes C4, C5 in z
    L = -w4 * (C4 * z + b34) - w5 * (C5 * z + b34 + b35)
    L = L + s['s45'] * (np.log(d45) - w5) + s['s56'] * np.log(d56) + s['s46'] * np.log(d46)
    base = np.exp(L) / (d45 * d56) * jac               # dy4 dy5/(y4 (y5-y4)(1-y5)) = dw4 dw5/(d45 d56)
    y4, y5 = np.exp(-w4 - w5), np.exp(-w5)
    I = 0
    for t, tc, wt in zip(X, Xc, WX):
        lt, ltc = (np.log(t), np.log1p(-t)) if t < .5 else (np.log1p(-tc), np.log(tc))
        # y_1 integral, integrand y1^{s13-1} prod (y_j-y1)^{s1j}, moduli continued
        if slot == 0:                                  # y1 < 0, ray turned to stay between the arguments
            g = t / tc; m = np.exp(-(w4 + w5) / 2); y1 = g * m; dy = m * wt / tc ** 2
            v = y1 ** (s['s13'] - 1) * (y4 + y1) ** s['s14'] * (y5 + y1) ** s['s15'] * (1 + y1) ** s['s16']
        elif slot == 1:
            y1 = t * y4; dy = wt * y4
            v = y1 ** (s['s13'] - 1) * (y4 * tc) ** s['s14'] * (y5 * -np.expm1(lt - w4)) ** s['s15'] * (-np.expm1(lt - w4 - w5)) ** s['s16']
        elif slot == 2:                                # y1 = exp(-w5 - t w4)
            y1 = np.exp(-w5 - t * w4); dy = w4 * y1 * wt
            v = y1 ** (s['s13'] - 1) * (y1 * -np.expm1(-tc * w4)) ** s['s14'] * (y5 * -np.expm1(-t * w4)) ** s['s15'] * (-np.expm1(-w5 - t * w4)) ** s['s16']
        elif slot == 3:
            y1 = np.exp(-t * w5); dy = w5 * y1 * wt
            v = y1 ** (s['s13'] - 1) * (y1 * -np.expm1(-w4 - tc * w5)) ** s['s14'] * (y1 * -np.expm1(-tc * w5)) ** s['s15'] * (-np.expm1(-t * w5)) ** s['s16']
        else:
            y1 = 1 / tc; dy = wt / tc ** 2
            v = y1 ** (s['s13'] - 1) * (y1 * -np.expm1(ltc - w4 - w5)) ** s['s14'] * (y1 * -np.expm1(ltc - w5)) ** s['s15'] * (t / tc) ** s['s16']
        I = I + v * dy
    return (base * I).sum()


if __name__ == "__main__":
    print('s23=%.2f s123=%.2f ; expected -min(powers), integer shifts from the common Parke-Taylor factor' % (s23, s123))
    name = ['2 1 3', '3 1 4', '4 1 5', '5 1 6', '6 1 2']
    for k in range(5):
        out = []
        for d in (0, 45, 90, 135, 160):
            v = [np.log2(abs(amp(k, r * np.exp(1j * np.pi * d / 180)))) for r in (40, 80, 160, 320)]
            out.append('%d: ' % d + ' '.join('%.2f' % q for q in np.diff(v)))
        print('1 in', name[k], ' | '.join(out))
