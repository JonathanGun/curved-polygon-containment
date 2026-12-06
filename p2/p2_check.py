"""Independent replay of a P = 2 branch-and-bound certificate (does not import p2_search.py or fiv.py).

usage: p2_check.py CERT.npz [CERT.npz ...]

Claims checked, for the case curved/K/3/M/2 (K = +-1, M >= 3) named in the certificate header:
  lower: for every pose (z_A, z_B) in the root box, one of the stated tests holds, so no two unit
         triangles with disjoint interiors lie in the closed regular M-gon of side s_lo
         (proof-p2.md, Section 6: the root box covers every configuration up to symmetry);
  upper: the stored configuration of two triangles is certified at side s_hi by the site's own
         certifier (certify.certify_configuration: 256-bit intervals, strict containment, strict
         separation), and s_lo < s_hi; the gap s_hi/s_lo - 1 is printed (exact rationals).

1. Constants from the site library only (python/curved/rigorous.py, certify.py): wall covectors
   (certify.Geometry.container), cs_K(R_3), sn_K(R_3) (certify.Geometry), pi, cs_K(a) = cs_K(1)/cs_K(1/2),
   computed at 256 bits and rounded outward to binary64 intervals.
2. Root box: lower corner 0; rho_hi >= R_c(s_lo) (sn_K(rho_hi) > sn_K(s_lo/2)/sin(pi/M); for K = 1
   also rho_hi < 1.5 so that sn = sin is increasing); psi_A range >= pi/M; theta_A, psi_B ranges
   >= 2 pi; theta_B range >= 2 pi/3 (all decided with the site's rigorous pi).
3. Tree: rebuilt breadth-first from the split bits with the bisection rule (largest weighted width,
   first on ties, binary64 midpoint); the level sizes must match, so the leaves tile the root box.
4. Every leaf is checked with its stated test in this file's own interval arithmetic:
   binary64 +, -, * with every result rounded one ulp outward (np.nextafter; IEEE operations are
   correctly rounded, so one ulp covers the 0.5 ulp error); cos, sin, cs_K, sn_K, cs_K - 1 from their
   power series with an explicit tail bound; no libm function is applied to an interval. Enclosure:
   max of the natural extension and the mean-value form (gradient by forward-mode differentiation).
   The vertex model is written as the matrix T(rho, phi) applied to R(theta) u_k (the search uses a
   different arrangement), and cos, sin of an interval are evaluated about its midpoint. A leaf that fails is bisected (same rule) up to 4 more levels and every
   part must pass the same test.
   Tests (leaf codes):
     0  O strictly inside A's edge (1, 2): n = V2 x V1 has n.O = n_0 < 0 (V0 is on that side: n.V0 < 0)
     1  A's vertex 0 at distance < a from O: K (V0_0 - cs_K(a)) > 0 (cs_K monotone in the distance)
     2  overlap: every vertex has v_0 > 0 and for each of the 6 edge lines n = V_{e+1} x V_e of either
        piece, some vertex w of the other piece has n.w < 0 (the owner's side, as n.V_{e+2} < 0)
     3 + (3p + k) M + j   n_j . V_k(piece p) > 0
   Orientation: n_e . V_{e+2} = det(G) det(u_{e+1}, u_e, u_{e+2}) for a piece G P_0, and det(G) = 1,
   so the sign is checked once on the standard piece (orientation()).
Trusted: IEEE binary64 + - * (correct rounding), numpy's nextafter, float.fromhex, conversion of an
exact Fraction or of an mpmath number to binary64 (always followed by one nextafter step outward), mpmath's outward-rounded interval
arithmetic used by the site library. Every check raises CertFail (no assert).
"""
import json, math, os, sys, time
from fractions import Fraction
import numpy as np


def _curved_root():
    here = os.path.dirname(os.path.abspath(__file__))
    for c in (os.environ.get('POLYPACK_CURVED', ''), os.path.join(here, '..', 'curved'),
              os.path.join(here, '..', '..', '..', 'vendor', 'PolyPack', 'python', 'curved')):
        if c and os.path.isfile(os.path.join(c, 'rigorous.py')):
            return os.path.abspath(c)
    raise SystemExit('set POLYPACK_CURVED to the directory of python/curved/rigorous.py')


sys.path.insert(0, _curved_root())
import hashlib                                                          # noqa: E402
LIB_ID = ', '.join(f"{f} sha256 {hashlib.sha256(open(os.path.join(_curved_root(), f), 'rb').read()).hexdigest()[:16]}"
                   for f in ('rigorous.py', 'certify.py'))
import rigorous as rg      # noqa: E402
import certify as ct       # noqa: E402
from mpmath import iv      # noqa: E402

NEG, POS = -np.inf, np.inf


class CertFail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CertFail(msg)


# ------------------------------------------------------------------ interval arithmetic (own code)
class J:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, float)
        self.hi = self.lo if hi is None else np.asarray(hi, float)

    @staticmethod
    def out(lo, hi):
        return J(np.nextafter(lo, NEG), np.nextafter(hi, POS))

    def __add__(a, b):
        if isinstance(b, Dual):
            return NotImplemented
        b = b if isinstance(b, J) else J(b)
        return J.out(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__

    def __neg__(a):
        return J(-a.hi, -a.lo)

    def __sub__(a, b):
        if isinstance(b, Dual):
            return NotImplemented
        b = b if isinstance(b, J) else J(b)
        return J.out(a.lo - b.hi, a.hi - b.lo)

    def __rsub__(a, b):
        return J(b) - a

    def __mul__(a, b):
        if not isinstance(b, J):
            if isinstance(b, Dual):
                return NotImplemented
            b = J(b)
        p = np.stack(np.broadcast_arrays(a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi))
        return J.out(p.min(0), p.max(0))
    __rmul__ = __mul__

    def square(a):
        l2, h2 = a.lo * a.lo, a.hi * a.hi
        lo = np.where((a.lo <= 0) & (a.hi >= 0), 0.0, np.minimum(l2, h2))
        return J.out(lo, np.maximum(l2, h2))


def from_mp(x):
    """Outward binary64 interval of an mpmath interval."""
    return J(np.nextafter(float(x.a), NEG), np.nextafter(float(x.b), POS))


_FACT = {}


def inv_fact(m):
    if m not in _FACT:
        v = float(Fraction(1, math.factorial(m)))
        _FACT[m] = J(np.nextafter(v, NEG), np.nextafter(v, POS))
    return _FACT[m]


def ser(t, first):
    """Enclosure of sum_{k>=0} (-t)^k / (first + 2k)!.  With n terms summed, the tail is at most
    2 T^n / (first + 2n)! when T = max|t| satisfies 2 T <= (first + 2n + 1)(first + 2n + 2)
    (each later term is at most half the previous one); n is chosen so the tail is below 2^-60."""
    T = float(np.max(np.maximum(np.abs(t.lo), np.abs(t.hi)))) if t.lo.size else 0.0
    n = 2
    while not (2 * T <= (first + 2 * n + 1) * (first + 2 * n + 2)
               and (n * math.log(T) if T > 0 else -1e9) - math.lgamma(first + 2 * n + 1) < -60 * math.log(2)):
        n += 1
        need(n < 500, 'series argument too large')
    acc = inv_fact(first + 2 * n - 2)
    u = -t
    for k in range(n - 2, -1, -1):
        acc = acc * u + inv_fact(first + 2 * k)
    Tn = np.nextafter(np.maximum(np.abs(t.lo), np.abs(t.hi)) ** 1, POS)
    p = np.ones_like(Tn)
    for _ in range(n):
        p = np.nextafter(p * Tn, POS)
    tail = np.nextafter(2 * p * inv_fact(first + 2 * n).hi, POS) * (1 + 1e-12)
    return J.out(acc.lo - tail, acc.hi + tail)


def _cs(x):
    t = x.square()
    return ser(t, 0), x * ser(t, 1)


def trig(x):
    """(cos x, sin x) as cos(m + d) = cos m cos d - sin m sin d (and sin likewise) with m the binary64
    midpoint of x and d = x - m, each factor from the series; clipped to [-1, 1]."""
    m = 0.5 * (x.lo + x.hi)
    cm, sm = _cs(J(m))
    cd, sd = _cs(x - J(m))
    c, s = cm * cd - sm * sd, sm * cd + cm * sd
    return J(np.maximum(c.lo, -1.0), np.minimum(c.hi, 1.0)), J(np.maximum(s.lo, -1.0), np.minimum(s.hi, 1.0))


# ------------------------------------------------------------------ forward-mode differentiation
class Dual:
    """value v (J) and gradient g: tuple of 6 entries, each a J or None (zero)."""
    __slots__ = ('v', 'g')

    def __init__(self, v, g=(None,) * 6):
        self.v, self.g = v, g

    def __add__(a, b):
        if not isinstance(b, Dual):
            return Dual(a.v + b, a.g)
        return Dual(a.v + b.v, tuple(x if y is None else (y if x is None else x + y) for x, y in zip(a.g, b.g)))
    __radd__ = __add__

    def __neg__(a):
        return Dual(-a.v, tuple(None if x is None else -x for x in a.g))

    def __sub__(a, b):
        return a + (-b) if isinstance(b, Dual) else Dual(a.v - b, a.g)

    def __rsub__(a, b):
        return (-a) + b

    def __mul__(a, b):
        if not isinstance(b, Dual):
            return Dual(a.v * b, tuple(None if x is None else x * b for x in a.g))
        g = []
        for x, y in zip(a.g, b.g):
            t1 = None if x is None else x * b.v
            t2 = None if y is None else a.v * y
            g.append(t1 if t2 is None else (t2 if t1 is None else t1 + t2))
        return Dual(a.v * b.v, tuple(g))
    __rmul__ = __mul__


def var(x, i, grads):
    g = [None] * 6
    if grads:
        g[i] = J(1.0)
    return Dual(x, tuple(g))


def lift(f, df, x):
    """f(x) given f(x.v) and f'(x.v) as J."""
    return Dual(f, tuple(None if gi is None else df * gi for gi in x.g))


# ------------------------------------------------------------------ geometry
def vertices(z, base, K, cst, grads):
    """World vertices (3-vectors of Dual) of the piece with coordinates z[base:base+3]."""
    rho, psi, th = (var(z[base + i], base + i, grads) for i in range(3))
    t = rho.v.square() * float(K)
    Cv, Sv, Ev = ser(t, 0), rho.v * ser(t, 1), rho.v.square() * ser(t, 2) * float(-K)
    Cr = lift(Cv, Sv * float(-K), rho)          # cs_K' = -K sn_K
    Sr = lift(Sv, Cv, rho)                      # sn_K' = cs_K
    E = lift(Ev, Sv * float(-K), rho)           # (cs_K - 1)' = -K sn_K
    cp, sp = trig(psi.v)
    c = lift(sp, cp, psi)                       # cos(psi - pi/2) = sin psi
    s = lift(-cp, sp, psi)                      # sin(psi - pi/2) = -cos psi
    T = [[Cr, Sr * c * float(-K), Sr * s * float(-K)],
         [Sr * c, E * c * c + 1.0, E * c * s],
         [Sr * s, E * c * s, E * s * s + 1.0]]
    ct_, st_ = trig(th.v)
    cth, sth = lift(ct_, -st_, th), lift(st_, ct_, th)
    out = []
    for k in range(3):
        co, so = cst['alpha'][k]                # cos, sin of alpha_k = pi/2 + 2 pi k/3
        ca, sa = cth * co - sth * so, sth * co + cth * so
        u = (cst['cR'], ca * cst['sR'], sa * cst['sR'])
        out.append([T[i][0] * u[0] + T[i][1] * u[1] + T[i][2] * u[2] for i in range(3)])
    return out


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dotc(n, v):  # n constant (J), v Dual
    return v[0] * n[0] + v[1] * n[1] + v[2] * n[2]


def dotd(n, v):
    return n[0] * v[0] + n[1] * v[1] + n[2] * v[2]


def atoms(z, K, cst, code, M, grads):
    """The inequalities (Dual, must be > 0) that the test `code` asserts, as a list of groups;
    the test holds when every group has at least one member > 0."""
    A = vertices(z, 0, K, cst, grads)
    if code == 0:
        return [[-cross(A[2], A[1])[0]]]          # n . O = n_0; n . V0 < 0 by orientation()
    if code == 1:
        return [[(A[0][0] - cst['c_a']) * float(K)]]
    B = vertices(z, 3, K, cst, grads)
    if code == 2:
        groups = [[v[0]] for v in A + B]
        for P, Q in ((A, B), (B, A)):
            for e in range(3):
                n = cross(P[(e + 1) % 3], P[e])           # n . V_{e+2} < 0 by orientation()
                groups.append([-dotd(n, w) for w in Q])
        return groups
    c = code - 3
    j, pk = c % M, c // M
    p, k = divmod(pk, 3)
    need(p in (0, 1), 'bad wall code')
    return [[dotc(cst['walls'][j], (A, B)[p][k])]]


def orientation(cst):
    """n_e . V_{e+2} < 0 for n_e = V_{e+1} x V_e, every side e of every piece. For a piece G P_0,
    n_e . V_{e+2} = det(G) det(u_{e+1}, u_e, u_{e+2}) and det(G) = 1 (G = T(c) R(theta) preserves the form,
    so det(G)^2 = 1, and G depends continuously on (rho, theta) with G = I at 0); so it suffices to
    check the standard piece P_0, once."""
    u = [(cst['cR'], co * cst['sR'], so * cst['sR']) for co, so in cst['alpha']]
    for e in range(3):
        a, b, c = u[(e + 1) % 3], u[e], u[(e + 2) % 3]
        n = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
        d = n[0] * c[0] + n[1] * c[1] + n[2] * c[2]
        need(float(np.max(d.hi)) < 0, 'orientation of the standard piece')


def holds(lo, hi, K, cst, code, M):
    mid = 0.5 * (lo + hi)
    r = np.nextafter(np.maximum(hi - mid, mid - lo), POS)       # rounded up: z - mid in [-r, r]
    zb = [J(lo[:, i], hi[:, i]) for i in range(6)]
    zm = [J(mid[:, i]) for i in range(6)]
    gb = atoms(zb, K, cst, code, M, True)
    gm = atoms(zm, K, cst, code, M, False)
    ok = np.ones(len(lo), bool)
    for Lb, Lm in zip(gb, gm):
        any_ = np.zeros(len(lo), bool)
        for fb, fm in zip(Lb, Lm):
            mv = fm.v
            for i, gi in enumerate(fb.g):
                if gi is not None:
                    mv = mv + gi * J(-r[:, i], r[:, i])
            any_ |= np.maximum(fb.v.lo, mv.lo) > 0
        ok &= any_
    return ok


def bisect(lo, hi, w):
    ww = (hi - lo) * w
    j = np.argmax(ww, 1)
    rr = np.arange(len(lo))
    m = 0.5 * (lo[rr, j] + hi[rr, j])
    L = np.empty((2 * len(lo), 6)); H = np.empty((2 * len(lo), 6))
    L[0::2], H[0::2], L[1::2], H[1::2] = lo, hi, lo, hi
    H[2 * rr, j] = m
    L[2 * rr + 1, j] = m
    return L, H


def check_leaves(lo, hi, codes, K, cst, M, w, batch=4096):
    extra = 0
    for code in np.unique(codes):
        sel = np.nonzero(codes == code)[0]
        for i in range(0, len(sel), batch):
            l, h = lo[sel[i:i + batch]], hi[sel[i:i + batch]]
            for depth in range(5):
                ok = holds(l, h, K, cst, int(code), M)
                l, h = l[~ok], h[~ok]
                if not len(l):
                    break
                need(depth < 4, f'a leaf with code {code} does not close (box lo={l[0].tolist()})')
                extra += len(l)
                l, h = bisect(l, h, w)
    return extra


# ------------------------------------------------------------------ certificate
def round_up(x, digits=4):
    """Decimal string >= the positive Fraction x, with `digits` significant digits."""
    need(x > 0, 'gap is not positive')
    e = len(str(x.numerator // x.denominator)) - 1 if x >= 1 else -len(str(x.denominator // x.numerator))
    while Fraction(10) ** e > x:
        e -= 1
    while Fraction(10) ** (e + 1) <= x:
        e += 1
    q = Fraction(10) ** (e - digits + 1)
    m = -((-x) // q)
    if m >= 10 ** digits:                      # rounding up reached the next power of ten
        m, e = m // 10, e + 1
    return f'{m / 10 ** (digits - 1):.{digits - 1}f}e{e:+03d}'


def check(fn):
    t0 = time.time()
    d = np.load(fn, allow_pickle=False)
    head = json.loads(str(d['header']))
    need(head.get('format') == 'curved-p2-bb-1', 'format')
    K, N, M, P = head['K'], head['N'], head['M'], head['P']
    need(all(type(v) is int for v in (K, N, M, P)) and K in (-1, 1) and N == 3 and P == 2 and 3 <= M <= 100, 'header: case')
    s_lo = float.fromhex(head['s_lo'])
    need(math.isfinite(s_lo) and s_lo > 0, 's_lo')
    lo0, hi0 = ([float.fromhex(x) for x in b] for b in head['root'])
    need(len(lo0) == 6 and len(hi0) == 6 and all(math.isfinite(x) and x > 0 for x in hi0), 'root upper corner')
    w = np.array(head['weights'], float)
    need(w.shape == (6,) and np.all(w > 0), 'weights')
    iv.prec = 256
    pi = rg.pi_iv()
    Ki = rg.I(K)
    geo = ct.Geometry(Fraction(K), 3, M)
    geo.container(s_lo)
    cst = dict(walls=[[from_mp(x) for x in wl] for wl in geo.walls], cR=from_mp(geo.csR), sR=from_mp(geo.snR),
               alpha=[tuple(from_mp(x) for x in rg.cos_sin(pi / 2 + 2 * pi * k / 3)) for k in range(3)],
               c_a=from_mp(rg.csK(Ki, rg.I(1)) / rg.csK(Ki, rg.I(Fraction(1, 2)))))
    orientation(cst)
    # 2. root box
    need(lo0 == [0.0] * 6, 'root lower corner is not 0')
    target = rg.snK(Ki, rg.I(s_lo) / 2) / rg.cos_sin(pi / M)[1]
    for i in (0, 3):
        need((rg.snK(Ki, rg.I(hi0[i])) - target).a > 0 and (K < 0 or hi0[i] < 1.5), 'rho range below R_c(s_lo)')
    need((rg.I(hi0[1]) - pi / M).a >= 0, 'psi_A range')
    need((rg.I(hi0[2]) - 2 * pi).a >= 0 and (rg.I(hi0[4]) - 2 * pi).a >= 0, 'theta_A / psi_B range')
    need((rg.I(hi0[5]) - 2 * pi / 3).a >= 0, 'theta_B range')
    # upper bound with the site certifier
    up = head['upper']
    s_hi = float.fromhex(up['size'])
    cfg = dict(size=s_hi, pieces=[{k: float.fromhex(p[k]) for k in ('x', 'y', 'theta')} for p in up['pieces']])
    res = ct.certify_configuration(K, 3, M, 2, cfg)
    need(res.get('certified') is True, f"upper: site certifier refuses the configuration ({res.get('reason')})")
    need(Fraction(s_lo) < Fraction(s_hi), 'need s_lo < s_hi')
    gap = Fraction(s_hi) / Fraction(s_lo) - 1
    # 3. + 4. tree replay
    sizes = head['level_sizes']
    split = np.unpackbits(d['split'])
    codes = d['codes']
    need(sum(sizes) == head['nodes'] and len(split) >= head['nodes'] and not split[head['nodes']:].any(), 'split bits')
    need(len(codes) == head['leaves'], 'leaf count')
    need(sizes and sizes[0] == 1, 'level 0')
    lo, hi = np.array([lo0]), np.array([hi0])
    pos = cpos = 0
    extra = 0
    for li, n in enumerate(sizes):
        need(len(lo) == n, f'level {li}: size mismatch')
        sp = split[pos:pos + n].astype(bool)
        pos += n
        nl = int((~sp).sum())
        c = codes[cpos:cpos + nl]
        cpos += nl
        need(len(c) == nl, f'level {li}: missing leaf codes')
        need(np.all((c <= 2) | ((c >= 3) & (c < 3 + 6 * M))), f'level {li}: leaf code out of range')
        if nl:
            extra += check_leaves(lo[~sp], hi[~sp], c, K, cst, M, w)
        lo, hi = bisect(lo[sp], hi[sp], w) if sp.any() else (np.empty((0, 6)), np.empty((0, 6)))
    need(len(lo) == 0, 'tree continues past the last level')
    need(cpos == len(codes), 'unused leaf codes')
    print(f'{fn}: curved/{K}/3/{M}/2: certificate valid: no packing at s_lo={s_lo!r} ({len(codes)} leaves, '
          f'{extra} extra sub-boxes), site-certified packing at s_hi={s_hi!r}; s_hi/s_lo - 1 <= {round_up(gap)}; '
          f'{time.time() - t0:.0f}s; site library {LIB_ID}', flush=True)
    return gap


if __name__ == '__main__':
    bad = 0
    for fn in sys.argv[1:]:
        try:
            check(fn)
        except Exception as e:                # CertFail or anything else: this certificate fails
            bad += 1
            print(f'{fn}: FAILED: {type(e).__name__}: {e}', flush=True)
    sys.exit(1 if bad else 0)
