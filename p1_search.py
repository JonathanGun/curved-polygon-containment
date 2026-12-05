"""One unit regular N-gon in the smallest regular M-gon at K = -1 or K = +1 (P = 1): search, rigorous
branch-and-bound lower bound, rigorous upper bound, and certificate output.

usage: p1_search.py N M K [--tol 1e-9] [--cert FILE.gz] [--budget BOXES]

1. Optimiser (floating point, untrusted): a pose (rho, psi, theta) and the size s_opt it needs.
2. Upper bound (rigorous): the pose, as exact binary64 numbers, is checked with the site's certifier
   (python/curved/certify.py: Geometry, transform; 256-bit mpmath intervals, series with remainders)
   to lie strictly inside the container of side s_opt (1 + tol).
3. Lower bound (rigorous): branch-and-bound over the centre (rho, psi) and orientation theta showing
   that no pose fits in the container of side s1 = s_opt (1 - tol). A box is discarded when some
   vertex k is certainly strictly outside some wall j: n_j . v_k > 0 on the whole box.
   Arithmetic: numpy float intervals; each +, -, * result is widened by 1e-14 |x| + 1e-300, which
   dominates the 0.5 ulp rounding error of IEEE binary64 + - * (correctly rounded). No libm function
   is used on an interval: cos, sin, cosh, sinh are power series with an explicit tail bound,
   evaluated with + - * only (fiv.py). Constants (walls, vertex radius, angles, pi) come from the
   site's rigorous.py at 256 bits and are rounded outward to binary64.
4. Certificate (written only if both bounds hold): every discarded box (leaf) as its bisection path
   and the (vertex, wall) pair that discards it, plus s_hi and the certified pose. p1_check.py
   replays both bounds without this file.

Coordinates: centre c = exp_O(rho (cos phi, sin phi)) with phi = psi - pi/2, so cos phi = sin psi and
sin phi = -cos psi exactly; pose G = T(c) R(theta) as in certify.transform. Symmetry: rotations and
reflections of the container bring phi into [-pi/2, -pi/2 + pi/M] (psi in [0, pi/M]); the piece's
rotation by 2 pi/N brings theta into [0, 2 pi/N]; the centre lies in the container, so rho <= R_c(s1).
"""
import argparse, gzip, json, math, os, sys, time
from fractions import Fraction
import numpy as np
from scipy.optimize import minimize

from fiv import I, F, series, cos_sin, curved_root

sys.path.insert(0, curved_root())
import rigorous as rg      # noqa: E402  (site library)
import certify as ct       # noqa: E402  (site library)
from mpmath import iv      # noqa: E402

WTS = (1.0, 0.6, 0.6)      # bisection weights (rho, psi, theta); the checker uses the same rule


# ------------------------------------------------------------------ rigorous constants (site library)
def constants(N, M, K, s1):
    Kq = Fraction(K)
    geo = ct.Geometry(Kq, N, M)
    geo.container(s1)
    pi = rg.pi_iv()
    walls = [tuple(F(x) for x in w) for w in geo.walls]
    cR, sR = F(geo.csR), F(geo.snR)
    offs = [tuple(F(x) for x in rg.cos_sin(pi / 2 + 2 * pi * k / N)) for k in range(N)]
    # root box: rho <= R_c(s1), sn_K(R_c) = sn_K(s1/2)/sin(pi/M); certify rho_hi with the series
    target = rg.snK(geo.K, rg.I(s1) / 2) / rg.cos_sin(pi / M)[1]
    g = float(target.b)
    r = (math.asinh(g) if K < 0 else math.asin(min(1.0, g))) * (1 + 1e-9) + 1e-12
    while not (rg.snK(geo.K, rg.I(r)) - target).a > 0:
        r *= 1 + 1e-6
        if K > 0 and r >= 1.5:     # sn_K = sin is increasing only below pi/2; the checker requires rho_hi < 1.5
            raise ValueError('container circumradius too close to pi/2')
    psi_hi = float((pi / M).b) * (1 + 1e-15)
    th_hi = float((2 * pi / N).b) * (1 + 1e-15)
    return dict(walls=walls, cR=cR, sR=sR, offs=offs, root=([0.0, 0.0, 0.0], [r, psi_hi, th_hi]))


# ------------------------------------------------------------------ interval model of n_j . v_k
def _trig(rho, psi, th, K):
    t = rho.sq() * float(K)                       # series(t, .) = sum (-t)^k/(.)!, t = K rho^2
    Cr = series(t, 0)
    Sr = rho * series(t, 1)
    E = rho.sq() * series(t, 2) * float(-K)       # E = cs_K(rho) - 1 = -K rho^2 V(K rho^2)
    cps, sps = cos_sin(psi)
    c, s = sps, -cps                              # cos phi, sin phi
    cth, sth = cos_sin(th)
    return Cr, Sr, E, c, s, cth, sth


def values_and_grads(lo, hi, C, K, grads=True):
    """For every (vertex k, wall j): interval of n_j . v_k over the boxes, and (if grads) interval
    gradients over the boxes. Returns lists indexed by k*M + j."""
    rho, psi, th = (I(lo[:, i], hi[:, i]) for i in range(3))
    Cr, Sr, E, c, s, cth, sth = _trig(rho, psi, th, K)
    kk = float(K)
    out = []
    cR, sR = C['cR'], C['sR']
    for (co, so) in C['offs']:
        ca = cth * co - sth * so                  # cos(theta + off_k)
        sa = sth * co + cth * so                  # sin(theta + off_k)
        w0, w1, w2 = cR, sR * ca, sR * sa
        d = c * w1 + s * w2
        v0 = Cr * w0 - (Sr * d) * kk
        v1 = Sr * c * w0 + w1 + E * d * c
        v2 = Sr * s * w0 + w2 + E * d * s
        if grads:
            # d/drho: dCr = -K Sr, dSr = Cr, dE = -K Sr
            dS_, dE_ = Cr, Sr * (-kk)
            r0 = dE_ * w0 - (dS_ * d) * kk
            r1 = dS_ * c * w0 + dE_ * d * c
            r2 = dS_ * s * w0 + dE_ * d * s
            # d/dpsi: dc = -s, ds = c
            dd = c * w2 - s * w1
            p0 = (Sr * dd) * (-kk)
            p1 = -(Sr * s * w0) + E * (dd * c - d * s)
            p2 = Sr * c * w0 + E * (dd * s + d * c)
            # d/dtheta: dw1 = -sR sa, dw2 = sR ca
            dw1, dw2 = -(sR * sa), sR * ca
            dt = c * dw1 + s * dw2
            t0 = (Sr * dt) * (-kk)
            t1 = dw1 + E * dt * c
            t2 = dw2 + E * dt * s
        for n in C['walls']:
            f = n[0] * v0 + n[1] * v1 + n[2] * v2
            if grads:
                g = (n[0] * r0 + n[1] * r1 + n[2] * r2, n[0] * p0 + n[1] * p1 + n[2] * p2,
                     n[0] * t0 + n[1] * t1 + n[2] * t2)
                out.append((f, g))
            else:
                out.append((f, None))
    return out


def lower_bounds(lo, hi, C, K):
    """Lower bound of n_j . v_k over each box for every pair: max(natural extension, mean-value form).
    Returns array (boxes, pairs)."""
    nat = values_and_grads(lo, hi, C, K)
    mid = 0.5 * (lo + hi)
    rad = np.maximum(mid - lo, hi - mid) * (1 + 1e-12) + 5e-324
    cen = values_and_grads(mid, mid, C, K, grads=False)
    res = []
    for (f, g), (f0, _) in zip(nat, cen):
        mv = f0
        for i in range(3):
            mv = mv + g[i] * I(-rad[:, i], rad[:, i])
        res.append(np.maximum(f.lo, mv.lo))
    return np.stack(res, 1)


# ------------------------------------------------------------------ branch and bound
def bb(N, M, K, s1, cert=None, batch=8192, min_w=1e-13, budget=4e8):
    C = constants(N, M, K, s1)
    lo0, hi0 = (np.array([x]) for x in C['root'])
    stack = [(lo0, hi0, np.array([1], dtype=object))]
    leaves = [] if cert else None
    n = 0
    wts = np.array(WTS)
    while stack:
        lo, hi, path = stack.pop()
        if len(lo) > batch:
            stack.append((lo[batch:], hi[batch:], path[batch:]))
            lo, hi, path = lo[:batch], hi[:batch], path[:batch]
        n += len(lo)
        lb = lower_bounds(lo, hi, C, K)
        best = lb.argmax(1)
        done = lb[np.arange(len(lo)), best] > 0
        if leaves is not None:
            for p, b in zip(path[done], best[done]):
                leaves.append((int(p), int(b)))
        keep = np.nonzero(~done)[0]
        if not len(keep):
            continue
        kl, kh, kp = lo[keep], hi[keep], path[keep]
        w = (kh - kl) * wts
        j = np.argmax(w, 1)
        r = np.arange(len(keep))
        if w[r, j].min() < min_w or n > budget:
            return False, n, 0.5 * (kl[0] + kh[0]), None, None, C
        m = 0.5 * (kl[r, j] + kh[r, j])
        ah = kh.copy(); ah[r, j] = m
        bl = kl.copy(); bl[r, j] = m
        stack.append((np.concatenate([kl, bl]), np.concatenate([ah, kh]),
                      np.concatenate([kp * 2, kp * 2 + 1])))
    return True, n, None, (len(leaves) if leaves is not None else None), leaves, C


def write_cert(fn, N, M, K, s1, C, leaves, s_hi, pose):
    """Leaves in depth-first order. A path is an int with a leading 1 bit; bit i after it is the side
    (0 = lower half, 1 = upper half) of the i-th bisection. DFS order = lexicographic bit order."""
    maxd = max(p.bit_length() for p, _ in leaves)
    leaves.sort(key=lambda t: t[0] << (maxd - t[0].bit_length()))
    head = dict(N=N, M=M, K=K, s1=s1.hex(), root=[[x.hex() for x in b] for b in C['root']],
                weights=WTS, leaves=len(leaves), pair_index='k*M + j (vertex k, wall j)',
                s_hi=s_hi.hex(), pose_xytheta=[v.hex() for v in pose])
    with gzip.open(fn, 'wt') as f:
        f.write(json.dumps(head) + '\n')
        for p, b in leaves:
            f.write(f'{p:x} {b}\n')


# ------------------------------------------------------------------ untrusted optimiser
def _float_side(z, N, M, K, R):
    rho, psi, th = z
    if rho < 0: return 1e9
    if K < 0: Cr, Sr, E = math.cosh(rho), math.sinh(rho), math.cosh(rho) - 1
    else: Cr, Sr, E = math.cos(rho), math.sin(rho), math.cos(rho) - 1
    c, s = math.sin(psi), -math.cos(psi)
    cR, sR = (math.cosh(R), math.sinh(R)) if K < 0 else (math.cos(R), math.sin(R))
    a = np.pi / 2 + th + 2 * np.pi * np.arange(N) / N
    w1, w2 = sR * np.cos(a), sR * np.sin(a)
    d = c * w1 + s * w2
    v0 = Cr * cR - K * Sr * d
    v1 = Sr * c * cR + w1 + E * d * c
    v2 = Sr * s * cR + w2 + E * d * s
    if np.any(v0 <= 0): return 1e9
    b = -np.pi / 2 + 2 * np.pi * np.arange(M) / M
    x = (np.outer(np.cos(b), v1) + np.outer(np.sin(b), v2)) / v0
    m = x.max()                                          # tn_K(h) of the needed apothem
    if K < 0:
        if m >= 1: return 1e9
        y = math.sinh(math.atanh(m)) * math.tan(math.pi / M)
        return 2 * math.atanh(y) if y < 1 else 1e9
    return 2 * math.atan(math.sin(math.atan(m)) * math.tan(math.pi / M))


def optimise(N, M, K):
    R = (math.asinh(math.sinh(.5) / math.sin(math.pi / N)) if K < 0
         else math.asin(math.sin(.5) / math.sin(math.pi / N)))
    f = lambda z: _float_side(z, N, M, K, R)
    rmax = 3.0 if K < 0 else 1.5
    cands = sorted((f((r, p, t)), (r, p, t)) for r in np.linspace(0, rmax, 31)
                   for p in np.linspace(0, math.pi / M, 7) for t in np.linspace(0, 2 * math.pi / N, 25))
    best = cands[0]
    for v, z in cands[:12]:
        for _ in range(2):
            r = minimize(f, z, method='Nelder-Mead', options=dict(xatol=1e-15, fatol=1e-17, maxiter=40000))
            z = r.x
        if r.fun < best[0]:
            best = (r.fun, tuple(r.x))
    return best, f


# ------------------------------------------------------------------ upper bound with the site certifier
def upper_certified(N, M, K, pose, size):
    rho, psi, th = pose
    x, y = rho * math.sin(psi), -rho * math.cos(psi)     # exact binary64 pose that is certified
    geo = ct.Geometry(Fraction(K), N, M)
    geo.container(size)
    P = tuple(rg.I(v) for v in (x, y, th))
    for v in geo.verts:
        w = ct.transform(geo, P, v)
        if not w[0].a > 0:
            return False, (x, y, th)
        for n in geo.walls:
            if not ct.dot(n, w).b < 0:
                return False, (x, y, th)
    return True, (x, y, th)


def solve(N, M, K, tol=1e-9, cert=None, budget=4e8):
    t0 = time.time()
    (s_opt, z), f = optimise(N, M, K)
    if s_opt >= 1e8:
        return dict(N=N, M=M, K=K, status='optimiser found no fitting pose')
    nbox = 0
    for _ in range(5):          # a surviving box means the optimiser missed a better pose
        s1 = s_opt * (1 - tol)
        ok, nb, wit, nleaves, leaves, C = bb(N, M, K, s1, cert=cert, budget=budget)
        nbox += nb
        nfinal = nb
        if ok:
            break
        r = minimize(f, wit, method='Nelder-Mead', options=dict(xatol=1e-16, fatol=1e-18, maxiter=40000))
        if not r.fun < s_opt * (1 - tol / 4):
            break
        s_opt, z = r.fun, tuple(r.x)
    up, xyz = upper_certified(N, M, K, z, s_opt * (1 + tol))
    if cert and ok and up:
        write_cert(cert, N, M, K, s1, C, leaves, s_opt * (1 + tol), xyz)
    return dict(N=N, M=M, K=K, s=s_opt, s_lower=s1, s_upper=s_opt * (1 + tol), pose_xytheta=xyz,
                lower_proved=bool(ok), upper_certified=up, boxes=nbox, boxes_final=nfinal, leaves=nleaves,
                secs=round(time.time() - t0, 1), rho=abs(z[0]))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('N', type=int); ap.add_argument('M', type=int); ap.add_argument('K', type=int, choices=(-1, 1))
    ap.add_argument('--tol', type=float, default=1e-9)
    ap.add_argument('--cert')
    ap.add_argument('--budget', type=float, default=4e8)
    a = ap.parse_args()
    print(json.dumps(solve(a.N, a.M, a.K, a.tol, a.cert, a.budget)), flush=True)
