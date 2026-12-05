"""P = 1, gcd(N, M) >= 2, concentric optimum: lower bound = Lemma L on the disc rho <= r0 plus the
branch-and-bound of ../p1_search.py on the rest of the pose box, rho in [r0, rho_max].

usage: p1v2_search.py N M K [--tol 1e-9] [--cert FILE.gz] [--budget BOXES] [--out FILE.json]

The candidate s_opt and the pose come from rerun2/N_M_K.json (the 2026-12-06 run of ../p1_search.py and
its certified upper pose); s1 = s_opt (1 - tol), s_hi = s_opt (1 + tol). r0 is the largest binary64
radius that local_lemma.local_ok accepts. The B&B is p1_search's (same test, same bisection rule),
only the root box starts at rho = r0. The certificate header adds r0; p1v2_check.py re-verifies
Lemma L at r0 and replays the leaves."""
import argparse, gzip, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, HERE)
from local_lemma import best_r0, local_ok                       # noqa: E402
import p1_search as ps                                         # noqa: E402


def bb(N, M, K, s1, r0, cert=False, batch=8192, min_w=1e-13, budget=4e8):
    """p1_search.bb with the root box's rho range [r0, rho_max]."""
    C = ps.constants(N, M, K, s1)
    C['root'][0][0] = r0
    lo0, hi0 = (np.array([x]) for x in C['root'])
    stack = [(lo0, hi0, np.array([1], dtype=object))]
    leaves = [] if cert else None
    n = 0
    wts = np.array(ps.WTS)
    while stack:
        lo, hi, path = stack.pop()
        if len(lo) > batch:
            stack.append((lo[batch:], hi[batch:], path[batch:]))
            lo, hi, path = lo[:batch], hi[:batch], path[:batch]
        n += len(lo)
        lb = ps.lower_bounds(lo, hi, C, K)
        best = lb.argmax(1)
        done = lb[np.arange(len(lo)), best] > 0
        if leaves is not None:
            leaves.extend((int(p), int(b)) for p, b in zip(path[done], best[done]))
        keep = np.nonzero(~done)[0]
        if not len(keep):
            continue
        kl, kh, kp = lo[keep], hi[keep], path[keep]
        w = (kh - kl) * wts
        j = np.argmax(w, 1)
        r = np.arange(len(keep))
        if w[r, j].min() < min_w or n > budget:
            return False, n, (kl[0], kh[0]), leaves, C
        m = 0.5 * (kl[r, j] + kh[r, j])
        ah = kh.copy(); ah[r, j] = m
        bl = kl.copy(); bl[r, j] = m
        stack.append((np.concatenate([kl, bl]), np.concatenate([ah, kh]),
                      np.concatenate([kp * 2, kp * 2 + 1])))
    return True, n, None, leaves, C


def solve(N, M, K, tol=1e-9, cert=None, budget=4e8):
    t0 = time.time()
    v1 = json.load(open(os.path.join(HERE, 'rerun2', f'{N}_{M}_{K}.json')))
    s_opt = v1['s']
    s1, s_hi = s_opt * (1 - tol), s_opt * (1 + tol)
    x, y, th = v1['pose_xytheta']
    up = _upper_xy(N, M, K, (x, y, th), s_hi)
    r0 = best_r0(K, N, M, s1)
    t_local = time.time() - t0
    ok, n, wit, leaves, C = bb(N, M, K, s1, r0, cert=bool(cert), budget=budget)
    if cert and ok and up and r0 > 0:
        ps.write_cert(cert, N, M, K, s1, C, leaves, s_hi, (x, y, th))
        _add_r0(cert, r0)
    return dict(id=f'curved/{K}/{N}/{M}/1', N=N, M=M, K=K, gcd=math.gcd(N, M), tol=tol, s=s_opt, s_lower=s1,
                s_upper=s_hi, r0=r0, local_ok=local_ok(K, N, M, s1, r0), upper_certified=bool(up),
                lower_proved=bool(ok and r0 > 0), boxes=n, leaves=len(leaves) if leaves is not None else None,
                witness=None if wit is None else [list(map(float, wit[0])), list(map(float, wit[1]))],
                secs=round(time.time() - t0, 1), secs_local=round(t_local, 2))


def _upper_xy(N, M, K, xyt, size):
    """Certify the stored (x, y, theta) itself (p1_search.upper_certified recomputes x, y from rho, psi)."""
    from fractions import Fraction
    geo = ps.ct.Geometry(Fraction(K), N, M)
    geo.container(size)
    P = tuple(ps.rg.I(v) for v in xyt)
    for v in geo.verts:
        w = ps.ct.transform(geo, P, v)
        if not w[0].a > 0 or not all(ps.ct.dot(nn, w).b < 0 for nn in geo.walls):
            return False
    return True


def _add_r0(fn, r0):
    with gzip.open(fn, 'rt') as f:
        head = json.loads(f.readline())
        rest = f.read()
    head['r0'] = r0.hex()
    head['lower_method'] = 'Lemma L on rho <= r0 (local_lemma.py), branch-and-bound on rho >= r0'
    with gzip.open(fn, 'wt') as f:
        f.write(json.dumps(head) + '\n' + rest)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('N', type=int); ap.add_argument('M', type=int); ap.add_argument('K', type=int, choices=(-1, 1))
    ap.add_argument('--tol', type=float, default=1e-9)
    ap.add_argument('--cert')
    ap.add_argument('--budget', type=float, default=4e8)
    a = ap.parse_args()
    print(json.dumps(solve(a.N, a.M, a.K, a.tol, a.cert, a.budget)), flush=True)
