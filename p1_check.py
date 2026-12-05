"""Independent replay of a P = 1 branch-and-bound certificate (does not import p1_search.py or fiv.py).

usage: p1_check.py CERT.gz [CERT.gz ...]

Claims checked, for the case (K = +-1, N, M) in the certificate header:
  lower: no pose (rho, psi, theta) in the root box puts the unit N-gon inside the closed regular M-gon of
         side s1, i.e. for every pose some vertex k and wall j have n_j . v_k > 0;
  upper: the stored pose (x, y, theta), read as exact binary64 numbers, puts it strictly inside the
         M-gon of side s_hi (site certifier: certify.Geometry, certify.transform, 256-bit intervals);
  and s_hi / s1 - 1 < 2.1e-9 (exact rational arithmetic).

1. Constants from the site's library only (python/curved: certify.Geometry for walls and vertices,
   rigorous.py for pi, cos, sin, cs_K, sn_K): mpmath interval arithmetic (outward rounding, + - * /
   sqrt trusted), transcendental functions as power series with explicit remainder bounds.
2. Root box covers the domain: lower corner 0; rho_hi >= R_c(s1) (sn_K(rho_hi) > sn_K(s1/2)/sin(pi/M),
   sn_K increasing on the relevant range); psi_hi >= pi/M; theta_hi >= 2 pi/N.
3. Coverage: the leaves, in depth-first order, are replayed against the bisection rule (split the
   coordinate with the largest weighted width, weights from the header, first one on ties, at the
   binary64 midpoint); a leaf that is not reached, or a node with no leaf below it, fails.
4. Each leaf is closed by its stated pair (k, j): the lower end of an enclosure of n_j . v_k over the
   box is > 0. Enclosure: max of the natural extension and the mean-value form
   f(mid) + sum_i g_i(box) [-r_i, r_i], the gradient g(box) from forward-mode automatic
   differentiation in interval arithmetic (only the elementary identities cs_K' = -K sn_K, sn_K' = cs_K,
   cos' = -sin, sin' = cos are entered by hand). A leaf that does not close this way is bisected in all
   three coordinates (up to 3 levels) and each part checked.
Trusted: mpmath's outward-rounded interval +, -, *, /, sqrt and integer powers (used by rigorous.py).
"""
import gzip, json, math, os, sys, time
from fractions import Fraction


def _curved_root():
    here = os.path.dirname(os.path.abspath(__file__))
    for c in (os.environ.get('POLYPACK_CURVED', ''), os.path.join(here, '..', 'curved'),
              os.path.join(here, '..', '..', '..', 'vendor', 'PolyPack', 'python', 'curved')):
        if c and os.path.isfile(os.path.join(c, 'rigorous.py')):
            return os.path.abspath(c)
    raise SystemExit('set POLYPACK_CURVED to the directory of python/curved/rigorous.py')


sys.path.insert(0, _curved_root())
import rigorous as rg      # noqa: E402
import certify as ct       # noqa: E402
from mpmath import iv, mpf  # noqa: E402

PREC = 80                  # working precision of the replay (constants are computed at 256 bits first)


class CertFail(Exception):
    pass


def need(cond, msg):
    """Fail closed (not an assert, so python -O cannot skip it)."""
    if not cond:
        raise CertFail(msg)


class D:
    """Interval value with an interval gradient over (rho, psi, theta)."""
    __slots__ = ('v', 'g')

    def __init__(self, v, g=(0, 0, 0)):
        self.v, self.g = v, g

    def __add__(a, b):
        if not isinstance(b, D): return D(a.v + b, a.g)
        return D(a.v + b.v, tuple(x + y for x, y in zip(a.g, b.g)))
    __radd__ = __add__

    def __sub__(a, b):
        if not isinstance(b, D): return D(a.v - b, a.g)
        return D(a.v - b.v, tuple(x - y for x, y in zip(a.g, b.g)))

    def __neg__(a):
        return D(-a.v, tuple(-x for x in a.g))

    def __mul__(a, b):
        if not isinstance(b, D): return D(a.v * b, tuple(x * b for x in a.g))
        return D(a.v * b.v, tuple(x * b.v + a.v * y for x, y in zip(a.g, b.g)))
    __rmul__ = __mul__


def chain(x, fv, dfv):
    """f(x) as a D, given f(x.v) and f'(x.v) as intervals."""
    return D(fv, tuple(dfv * gi for gi in x.g))


def f_pair(K, cR, sR, off, wall, rho, psi, th):
    """n_j . T(rho, psi) R(theta) u_k with T as in certify.transform (phi = psi - pi/2)."""
    Ki = rg.I(K)
    t = rho.v * rho.v * Ki
    Cr_v, Sr_v = rg.Cfun(t), rho.v * rg.Sfun(t)
    Cr = chain(rho, Cr_v, -Ki * Sr_v)                       # cs_K, derivative -K sn_K
    Sr = chain(rho, Sr_v, Cr_v)                             # sn_K, derivative cs_K
    E = chain(rho, -Ki * rho.v * rho.v * rg.Vfun(t), -Ki * Sr_v)   # cs_K - 1
    cp, sp = rg.cos_sin(psi.v)
    c = chain(psi, sp, cp)                                  # cos phi = sin psi
    s = chain(psi, -cp, sp)                                 # sin phi = -cos psi
    ct_, st_ = rg.cos_sin(th.v)
    cth, sth = chain(th, ct_, -st_), chain(th, st_, ct_)
    co, so = off
    ca = cth * co - sth * so
    sa = sth * co + cth * so
    w0, w1, w2 = cR, ca * sR, sa * sR
    d = c * w1 + s * w2
    v0 = Cr * w0 - Sr * d * Ki
    v1 = Sr * c * w0 + w1 + E * d * c
    v2 = Sr * s * w0 + w2 + E * d * s
    return v0 * wall[0] + v1 * wall[1] + v2 * wall[2]


def leaf_lower(K, cR, sR, off, wall, lo, hi):
    box = [iv.mpf([mpf(a), mpf(b)]) for a, b in zip(lo, hi)]
    unit = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    args = [D(box[i], tuple(iv.mpf(u) for u in unit[i])) for i in range(3)]
    fb = f_pair(K, cR, sR, off, wall, *args)
    mid = [0.5 * (a + b) for a, b in zip(lo, hi)]            # binary64 midpoint, exact as an mpf
    fm = f_pair(K, cR, sR, off, wall, *[D(iv.mpf(m), (0, 0, 0)) for m in mid]).v
    mv = fm
    for i in range(3):
        r = max((iv.mpf(hi[i]) - iv.mpf(mid[i])).b, (iv.mpf(mid[i]) - iv.mpf(lo[i])).b)   # upper ends, no interval max
        mv = mv + fb.g[i] * iv.mpf([-r, r])
    return max(fb.v.a, mv.a)


def split_axis(lo, hi, wts):
    w = [(hi[i] - lo[i]) * wts[i] for i in range(3)]
    return w.index(max(w))


def closes(K, cR, sR, off, wall, lo, hi, depth=0):
    if leaf_lower(K, cR, sR, off, wall, lo, hi) > 0:
        return True
    if depth == 3:
        return False
    m = [0.5 * (a + b) for a, b in zip(lo, hi)]
    for mask in range(8):
        l2 = [m[i] if mask >> i & 1 else lo[i] for i in range(3)]
        h2 = [hi[i] if mask >> i & 1 else m[i] for i in range(3)]
        if not closes(K, cR, sR, off, wall, l2, h2, depth + 1):
            return False
    return True


def check(fn):
    t0 = time.time()
    with gzip.open(fn, 'rt') as f:
        head = json.loads(f.readline())
        leaves = [(int(p, 16), int(b)) for p, b in (ln.split() for ln in f)]
    N, M, K = head['N'], head['M'], head['K']
    need(K in (-1, 1) and len(leaves) == head['leaves'], 'header')
    s1 = float.fromhex(head['s1'])
    lo0, hi0 = ([float.fromhex(x) for x in b] for b in head['root'])
    wts = head['weights']
    iv.prec = 256
    geo = ct.Geometry(Fraction(K), N, M)
    geo.container(s1)
    pi = rg.pi_iv()
    Ki = rg.I(K)
    # 2. root box covers the domain
    need(lo0 == [0.0, 0.0, 0.0], 'root lower corner')
    target = rg.snK(Ki, rg.I(s1) / 2) / rg.cos_sin(pi / M)[1]
    rho_ok = (rg.snK(Ki, rg.I(hi0[0])) - target).a > 0
    if K > 0:
        rho_ok = rho_ok and hi0[0] < 1.5            # sn = sin increasing on [0, 1.5] (< pi/2)
    need(rho_ok, 'rho_hi below R_c(s1)')
    need((rg.I(hi0[1]) - pi / M).a >= 0 and (rg.I(hi0[2]) - 2 * pi / N).a >= 0, 'angle range')
    walls, verts = geo.walls, geo.verts
    cR, sR = geo.csR, geo.snR
    offs = [rg.cos_sin(pi / 2 + 2 * pi * k / N) for k in range(N)]
    # upper bound with the site certifier
    s_hi = float.fromhex(head['s_hi'])
    need(Fraction(s_hi) / Fraction(s1) - 1 < Fraction(21, 10**10), 'bracket wider than 2.1e-9')
    up = ct.Geometry(Fraction(K), N, M)
    up.container(s_hi)
    pose = tuple(rg.I(float.fromhex(v)) for v in head['pose_xytheta'])
    for v in up.verts:
        w = ct.transform(up, pose, v)
        need(w[0].a > 0, 'upper: vertex outside the chart')
        for n in up.walls:
            need(ct.dot(n, w).b < 0, 'upper: vertex not strictly inside a wall')
    iv.prec = PREC
    # 3. + 4. depth-first replay
    idx = 0
    stack = [(lo0, hi0, 1)]
    nodes = 0
    while stack:
        lo, hi, p = stack.pop()
        nodes += 1
        need(idx < len(leaves), 'coverage: tree continues past the last leaf')
        q, pair = leaves[idx]
        if q == p:
            k, j = divmod(pair, M)
            need(closes(K, cR, sR, offs[k], walls[j], lo, hi), f'leaf {p:x} does not close')
            idx += 1
            continue
        dq, dp = q.bit_length(), p.bit_length()
        need(dq > dp and q >> (dq - dp) == p, f'coverage: no leaf under node {p:x}')
        a = split_axis(lo, hi, wts)
        m = 0.5 * (lo[a] + hi[a])
        l1, h0 = list(lo), list(hi)
        h0[a] = m
        l1[a] = m
        stack.append((l1, hi, 2 * p + 1))      # upper half after the lower half (LIFO)
        stack.append((lo, h0, 2 * p))
    need(idx == len(leaves), 'unused leaves')
    print(f'{fn}: N={N} M={M} K={K}: certificate valid: no fit at s_lo={s1!r}, fit at s_hi={s_hi!r}; '
          f'{len(leaves)} leaves, {nodes} nodes, {time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    for fn in sys.argv[1:]:
        check(fn)
