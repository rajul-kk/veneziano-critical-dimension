"""An S3-invariant insertion w(x) in the four-point disk integral with a singular point x0 off the real axis decays at most at rate 2pi/3. Usage: python insertion.py"""
import cmath, math, random
def rate(x):
    orb = [x, 1 - x, 1 / x, 1 / (1 - x), x / (x - 1), (x - 1) / x]
    return min(abs(cmath.phase(y / (1 - y))) for y in orb) / math.pi
random.seed(1)
m = max(rate(complex(random.gauss(0, 2), random.gauss(0, 2))) for _ in range(200000))
print('largest rate/pi over random x0: %.5f; at exp(i pi/3): %.5f' % (m, rate(cmath.exp(1j * math.pi / 3))))
