"""Float interval arithmetic in which only IEEE binary64 +, - and * are trusted (correctly rounded,
error <= 0.5 ulp <= 1.12e-16 |x|). Every result is widened outward by 1e-14 |x| + 1e-300, which
dominates that error, including subnormal results (absolute error <= 2^-1075), and the
rounding of the widening itself (1e-14 |x| is about 45 ulp). No libm function is applied to an
interval: cos/sin/cosh/sinh are the power series C, S, V of the site's rigorous.py,
    C(t) = sum (-t)^k/(2k)!,  S(t) = sum (-t)^k/(2k+1)!,  V(t) = sum (-t)^k/(2k+2)!,
cs_K(x) = C(K x^2), sn_K(x) = x S(K x^2), cs_K(x) - 1 = -K x^2 V(K x^2), cos x = C(x^2), sin x = x S(x^2),
summed by Horner's rule in interval arithmetic plus the tail bound 2 |t|^n/(first+2n)!, valid when
|t| <= (first+2n+1)(first+2n+2)/2 (successive terms then shrink by at least 1/2).
NaN never passes a test (comparisons with NaN are false), so a box with NaN is never discarded."""
import math, os
from fractions import Fraction
import numpy as np

PAD_REL, PAD_ABS = 1e-14, 1e-300


def _pad(lo, hi):
    return lo - (PAD_REL * np.abs(lo) + PAD_ABS), hi + (PAD_REL * np.abs(hi) + PAD_ABS)


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, float)
        self.hi = self.lo if hi is None else np.asarray(hi, float)

    def __add__(a, b):
        b = b if isinstance(b, I) else I(b)
        return I(*_pad(a.lo + b.lo, a.hi + b.hi))
    __radd__ = __add__

    def __neg__(a):
        return I(-a.hi, -a.lo)

    def __sub__(a, b):
        b = b if isinstance(b, I) else I(b)
        return I(*_pad(a.lo - b.hi, a.hi - b.lo))

    def __rsub__(a, b):
        return I(b) - a

    def __mul__(a, b):
        b = b if isinstance(b, I) else I(b)
        p = np.stack(np.broadcast_arrays(a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi))
        return I(*_pad(p.min(0), p.max(0)))
    __rmul__ = __mul__

    def sq(a):
        lo2, hi2 = a.lo * a.lo, a.hi * a.hi
        lo = np.where((a.lo <= 0) & (a.hi >= 0), 0.0, np.minimum(lo2, hi2))
        return I(*_pad(lo, np.maximum(lo2, hi2)))


def F(x):
    """Outward binary64 interval of an mpmath iv interval (float() of an mpf is correctly rounded)."""
    return I(np.nextafter(float(x.a), -np.inf), np.nextafter(float(x.b), np.inf))


def _coef(m):
    """Interval of 1/m! (float(Fraction) is correctly rounded; one ulp outward)."""
    v = float(Fraction(1, math.factorial(m)))
    return np.nextafter(v, 0.0), np.nextafter(v, np.inf)


_C = {}


def series(t, first):
    """Enclosure of sum_{k>=0} (-t)^k/(first+2k)! for every entry of the interval t."""
    T = np.maximum(np.abs(t.lo), np.abs(t.hi))
    Tm = float(T.max()) if T.size else 0.0
    n = 2
    while not (2 * Tm <= (first + 2 * n + 1) * (first + 2 * n + 2)
               and n * math.log(Tm + 1e-300) - math.lgamma(first + 2 * n + 1) < -50):
        n += 1
        if n > 400:
            raise ValueError('series argument too large')
    for k in range(n + 1):
        if (first, k) not in _C:
            _C[first, k] = _coef(first + 2 * k)
    u = -t
    acc = I(*_C[first, n - 1])
    for k in range(n - 2, -1, -1):
        acc = acc * u + I(*_C[first, k])
    p = np.ones_like(T)
    for _ in range(n):
        p = p * T
    tail = 2 * p * _C[first, n][1] * (1 + 1e-12) + 1e-300
    return I(*_pad(acc.lo - tail, acc.hi + tail))


def _clip(J):  # |cos|, |sin| <= 1
    return I(np.maximum(J.lo, -1.0), np.minimum(J.hi, 1.0))


def cos_sin(x):
    t = x.sq()
    return _clip(series(t, 0)), _clip(x * series(t, 1))


def curved_root():
    """Directory of the site's python/curved (rigorous.py, certify.py)."""
    here = os.path.dirname(os.path.abspath(__file__))
    for c in (os.environ.get('POLYPACK_CURVED', ''), os.path.join(here, '..', 'curved'),
              os.path.join(here, '..', '..', '..', 'vendor', 'PolyPack', 'python', 'curved')):
        if c and os.path.isfile(os.path.join(c, 'rigorous.py')):
            return os.path.abspath(c)
    raise SystemExit('set POLYPACK_CURVED to the directory of python/curved/rigorous.py')


if __name__ == '__main__':      # self-check: enclosures contain random point values
    rng = np.random.default_rng(0)
    a = rng.uniform(-3, 3, 5000); b = a + rng.uniform(0, 0.5, 5000)
    c, s = cos_sin(I(a, b))
    ch = series(I(a, b).sq() * -1.0, 0); sh = I(a, b) * series(I(a, b).sq() * -1.0, 1)
    v = I(a, b).sq() * series(I(a, b).sq() * -1.0, 2)
    x = a + rng.uniform(0, 1, (40, 5000)) * (b - a)
    for J, g in ((c, np.cos), (s, np.sin), (ch, np.cosh), (sh, np.sinh), (v, lambda y: np.cosh(y) - 1)):
        assert np.all(g(x) >= J.lo - 1e-15) and np.all(g(x) <= J.hi + 1e-15)
    c0, s0 = cos_sin(I(a)); assert np.max(c0.hi - c0.lo) < 1e-12 and np.max(s0.hi - s0.lo) < 1e-12
    print('fiv self-check ok')
