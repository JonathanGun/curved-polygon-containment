"""Lemma L (local disc around the concentric pose), rigorous check. Shared by p1v2_search.py and
p1v2_check.py; imports only the site library (python/curved), not the search code.

Lemma L. Let d = gcd(N, M) >= 2, L = lcm(N, M), and let a regular N-gon with circumradius R_N whose
centre is at distance r from O lie in the regular M-gon with apothem h. With c = cs_K(r),
X = cs_K(h) sn_K(R_N), Y = sn_K(h) cs_K(R_N) and eps = 1 if d = 2, 0 if d >= 3:
    E(c) := X cos(pi/L) (1 + c) - eps X |1 - c| - 2 c Y  <=  0.
So if E(1) > 0 and E(cs_K(r0)) > 0, then (E is affine in c on the c-range of [0, r0]) no piece whose
centre is within r0 of O fits. local_ok() decides exactly this, in mpmath interval arithmetic."""
import math, os, sys
from fractions import Fraction


def _curved_root():
    here = os.path.dirname(os.path.abspath(__file__))
    for c in (os.environ.get('POLYPACK_CURVED', ''), os.path.join(here, '..', '..', 'curved')):
        if c and os.path.isfile(os.path.join(c, 'rigorous.py')):
            return os.path.abspath(c)
    raise SystemExit('set POLYPACK_CURVED to the directory of python/curved/rigorous.py')


sys.path.insert(0, _curved_root())
import rigorous as rg      # noqa: E402
import certify as ct       # noqa: E402
from mpmath import iv      # noqa: E402


def local_terms(K, N, M, s1, r0):
    """Interval enclosures of E(1) and E(cs_K(r0)) for the container of side s1 (binary64)."""
    old = iv.prec
    iv.prec = 256
    try:
        d = math.gcd(N, M)
        if d < 2:
            raise ValueError('Lemma L needs gcd(N, M) >= 2')
        L = N * M // d
        geo = ct.Geometry(Fraction(K), N, M)
        geo.container(s1)
        n = geo.walls[0]                       # (-sn_K h, cs_K h cos b, cs_K h sin b)
        snh = -n[0]
        csh = rg.sqrt_pos(n[1] * n[1] + n[2] * n[2])
        X, Y = csh * geo.snR, snh * geo.csR
        cL = rg.cos_sin(rg.pi_iv() / L)[0]
        c0 = rg.csK(rg.I(K), rg.I(r0))
        eps = 1 if d == 2 else 0
        absd = (c0 - 1) if K < 0 else (1 - c0)  # |1 - c| on the c-range of [0, r0]
        E1 = 2 * (X * cL - Y)
        E0 = X * cL * (1 + c0) - eps * X * absd - 2 * c0 * Y
        return E1, E0, c0
    finally:
        iv.prec = old


def local_ok(K, N, M, s1, r0):
    """True only if Lemma L certainly excludes every centre within r0 of O."""
    if not (isinstance(r0, float) and 0 <= r0 < 1.0):
        return False
    E1, E0, c0 = local_terms(K, N, M, s1, r0)
    if K > 0 and not c0.a > 0:
        return False
    return bool(E1.a > 0 and E0.a > 0)


def best_r0(K, N, M, s1, iters=60):
    """Largest binary64 r0 (by bisection) that local_ok accepts; 0.0 if none."""
    if not local_ok(K, N, M, s1, 0.0):
        return 0.0
    lo, hi = 0.0, 0.5
    if local_ok(K, N, M, s1, hi):
        return hi
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if local_ok(K, N, M, s1, mid) else (lo, mid)
    return lo
