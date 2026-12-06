"""Two unit regular triangles in a regular M-gon at K = -1 or +1 (P = 2): rigorous branch-and-bound
lower bound and certificate output. Untrusted as a whole: p2_check.py replays the certificate.

usage: p2_search.py K M S_LO --cert FILE.npz [--budget BOXES] [--minw W]

Claim searched for: no two unit triangles with disjoint interiors lie in the closed regular M-gon of
side S_LO (proof-p2.md, Section 6). Pose space (6 coordinates, box order):
  piece A: rho_A, psi_A in [0, pi/M], theta_A in [0, 2 pi]    (A = a piece whose interior misses O)
  piece B: rho_B, psi_B in [0, 2 pi], theta_B in [0, 2 pi/3]
Centre c = exp_O(rho (cos phi, sin phi)), phi = psi - pi/2 (cos phi = sin psi, sin phi = -cos psi);
pose T(c) R(theta) as in the site's certify.transform; vertex k at direction pi/2 + theta + 2 pi k/3.
A box is a leaf when one test holds on the whole box (lower end of an interval enclosure > 0):
  code 0  O strictly inside the half-plane of A's edge (1, 2):  -(V2 x V1)_0 > 0
  code 1  A's vertex 0 closer than a to O:  K (V0_0 - cs_K(a)) > 0
  code 2  the triangles overlap: every vertex has v_0 > 0 and for each of the 6 edge lines some
          vertex of the other triangle is strictly on the inner side
  code 3 + (p*3 + k)*M + j   vertex k of piece p strictly outside wall j:  n_j . V_k > 0
Enclosures: max of the natural interval extension and the mean-value form with an interval
gradient from forward-mode differentiation. Arithmetic: fiv.py (binary64, outward padding, series).
Tree: breadth-first; at every level each node is a leaf (code) or split in the coordinate with the
largest weighted width (weights WTS, first on ties) at the binary64 midpoint.
"""
import argparse, json, math, os, sys, time
from fractions import Fraction
import numpy as np

from fiv import I, F, series, cos_sin, curved_root

sys.path.insert(0, curved_root())
import rigorous as rg      # noqa: E402  (site library)
import certify as ct       # noqa: E402  (site library)
from mpmath import iv      # noqa: E402

WTS = np.array([1.0, 0.6, 0.6, 1.0, 0.6, 0.6])
OPEN = 255


class D:
    """Interval value with a sparse interval gradient {coordinate: I}."""
    __slots__ = ('v', 'g')

    def __init__(self, v, g=None):
        self.v, self.g = v, (g or {})

    def __add__(a, b):
        if not isinstance(b, D):
            return D(a.v + b, a.g)
        g = dict(a.g)
        for k, x in b.g.items():
            g[k] = g[k] + x if k in g else x
        return D(a.v + b.v, g)
    __radd__ = __add__

    def __neg__(a):
        return D(-a.v, {k: -x for k, x in a.g.items()})

    def __sub__(a, b):
        return a + (-b) if isinstance(b, D) else D(a.v - b, a.g)

    def __rsub__(a, b):
        return (-a) + b

    def __mul__(a, b):
        if not isinstance(b, D):
            return D(a.v * b, {k: x * b for k, x in a.g.items()})
        g = {k: x * b.v for k, x in a.g.items()}
        for k, x in b.g.items():
            y = a.v * x
            g[k] = g[k] + y if k in g else y
        return D(a.v * b.v, g)
    __rmul__ = __mul__


def constants(K, M, s_lo):
    geo = ct.Geometry(Fraction(K), 3, M)
    geo.container(s_lo)
    pi = rg.pi_iv()
    Ki = rg.I(K)
    c_a = rg.csK(Ki, rg.I(1)) / rg.csK(Ki, rg.I(Fraction(1, 2)))       # cs_K(a), altitude a
    target = rg.snK(Ki, rg.I(s_lo) / 2) / rg.cos_sin(pi / M)[1]         # sn_K(R_c)
    g = float(target.b)
    r = (math.asinh(g) if K < 0 else math.asin(min(1.0, g))) * (1 + 1e-9) + 1e-12
    while not (rg.snK(Ki, rg.I(r)) - target).a > 0:
        r *= 1 + 1e-6
    tp = float((2 * pi).b) * (1 + 1e-15)
    return dict(walls=[tuple(F(x) for x in w) for w in geo.walls], cR=F(geo.csR), sR=F(geo.snR),
                offs=[tuple(F(x) for x in rg.cos_sin(pi / 2 + 2 * pi * k / 3)) for k in range(3)],
                c_a=F(c_a),
                root=([0.0] * 6, [r, float((pi / M).b) * (1 + 1e-15), tp, r, tp, float((2 * pi / 3).b) * (1 + 1e-15)]))


def piece(rho, psi, th, K, C, base, grads):
    """Vertices (3 lists of 3 D) of the piece with coordinates base..base+2."""
    t = rho.sq() * float(K)
    Cr, Sr, E = series(t, 0), rho * series(t, 1), rho.sq() * series(t, 2) * float(-K)
    cps, sps = cos_sin(psi)
    cth, sth = cos_sin(th)
    if grads:
        dS = Sr * float(-K)
        Cr, Sr, E = D(Cr, {base: dS}), D(Sr, {base: Cr}), D(E, {base: dS})
        c, s = D(sps, {base + 1: cps}), D(-cps, {base + 1: sps})
        cth, sth = D(cth, {base + 2: -sth}), D(sth, {base + 2: cth})
    else:
        Cr, Sr, E, c, s, cth, sth = (D(x) for x in (Cr, Sr, E, sps, -cps, cth, sth))
    cR, sR = C['cR'], C['sR']
    out = []
    for co, so in C['offs']:
        w1 = (cth * co - sth * so) * sR
        w2 = (sth * co + cth * so) * sR
        d = c * w1 + s * w2
        out.append([Cr * cR - Sr * d * float(K), Sr * c * cR + w1 + E * d * c, Sr * s * cR + w2 + E * d * s])
    return out


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dot(n, v):
    return n[0] * v[0] + n[1] * v[1] + n[2] * v[2]


def tests(lo, hi, K, C, grads):
    """List of test functions (D), and for the overlap test a nested list [line][vertex]."""
    z = [I(lo[:, i], hi[:, i]) for i in range(6)]
    A = piece(*z[:3], K, C, 0, grads)
    B = piece(*z[3:], K, C, 3, grads)
    simple = [-cross(A[2], A[1])[0], (A[0][0] - C['c_a']) * float(K)]
    walls = [dot(v, n) for P in (A, B) for v in P for n in C['walls']]
    pair = [[v[0]] for v in A + B]                 # every vertex in the chart domain (v_0 > 0)
    for P, Q in ((A, B), (B, A)):
        for e in range(3):
            n = cross(P[(e + 1) % 3], P[e])
            pair.append([-dot(n, w) for w in Q])
    return simple, walls, pair


def lower(fb, fm, r):
    """max(natural, mean value) lower end; fb over the box (with gradient), fm at the midpoint."""
    mv = fm.v
    for k, gk in fb.g.items():
        mv = mv + gk * I(-r[:, k], r[:, k])
    return np.maximum(fb.v.lo, mv.lo)


def classify(lo, hi, K, C):
    mid = 0.5 * (lo + hi)
    r = np.nextafter(np.maximum(hi - mid, mid - lo), np.inf)
    sb, wb, pb = tests(lo, hi, K, C, True)
    sm, wm, pm = tests(mid, mid, K, C, False)
    code = np.full(len(lo), OPEN, np.uint8)
    ov = np.full(len(lo), np.inf)
    for L_b, L_m in zip(pb, pm):
        ov = np.minimum(ov, np.max([lower(fb, fm, r) for fb, fm in zip(L_b, L_m)], 0))
    cand = [(0, lower(sb[0], sm[0], r)), (1, lower(sb[1], sm[1], r)), (2, ov)]
    cand += [(3 + i, lower(fb, fm, r)) for i, (fb, fm) in enumerate(zip(wb, wm))]
    for c, lb in cand:
        code[(code == OPEN) & (lb > 0)] = c
    return code


def bb(K, M, s_lo, budget, minw, batch=4096):
    C = constants(K, M, s_lo)
    lo0, hi0 = (np.array([x]) for x in C['root'])
    vol0 = float(np.prod(hi0 - lo0))
    lo, hi = lo0, hi0
    levels, n, t0, resolved = [], 0, time.time(), 0.0
    while len(lo):
        code = np.concatenate([classify(lo[i:i + batch], hi[i:i + batch], K, C) for i in range(0, len(lo), batch)])
        n += len(lo)
        leaf = code != OPEN
        resolved += float(np.prod(hi[leaf] - lo[leaf], 1).sum()) / vol0
        levels.append((~leaf, code[leaf]))
        kl, kh = lo[~leaf], hi[~leaf]
        w = (kh - kl) * WTS
        j = np.argmax(w, 1)
        rr = np.arange(len(kl))
        print(f'  level {len(levels)}: {len(lo)} nodes, {leaf.sum()} leaves, resolved {resolved:.9f}, '
              f'{n} total, {time.time() - t0:.0f}s', flush=True)
        if len(kl) and (w[rr, j].min() < minw or n > budget):
            return dict(proved=False, nodes=n, resolved=resolved, seconds=time.time() - t0,
                        open_box=[kl[0].tolist(), kh[0].tolist()])
        m = 0.5 * (kl[rr, j] + kh[rr, j])
        lo = np.empty((2 * len(kl), 6)); hi = np.empty((2 * len(kl), 6))
        lo[0::2], hi[0::2], lo[1::2], hi[1::2] = kl, kh, kl, kh
        hi[2 * rr, j] = m
        lo[2 * rr + 1, j] = m
    return dict(proved=True, nodes=n, resolved=resolved, seconds=time.time() - t0, levels=levels, C=C)


def write_cert(fn, K, M, s_lo, res):
    split = np.concatenate([s for s, _ in res['levels']])
    codes = np.concatenate([c for _, c in res['levels']])
    head = dict(format='curved-p2-bb-1', K=K, N=3, M=M, P=2, s_lo=float(s_lo).hex(),
                root=[[float(x).hex() for x in b] for b in res['C']['root']], weights=WTS.tolist(),
                level_sizes=[len(s) for s, _ in res['levels']], leaves=int(len(codes)), nodes=int(len(split)))
    np.savez_compressed(fn, header=np.array(json.dumps(head)), split=np.packbits(split), codes=codes)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('K', type=int); ap.add_argument('M', type=int); ap.add_argument('s_lo', type=float)
    ap.add_argument('--cert'); ap.add_argument('--budget', type=float, default=1e9)
    ap.add_argument('--minw', type=float, default=1e-13)
    a = ap.parse_args()
    res = bb(a.K, a.M, a.s_lo, a.budget, a.minw)
    print(json.dumps({k: v for k, v in res.items() if k not in ('levels', 'C')}), flush=True)
    if res['proved'] and a.cert:
        write_cert(a.cert, a.K, a.M, a.s_lo, res)
