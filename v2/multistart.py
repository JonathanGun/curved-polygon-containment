"""Untrusted float check (not part of any proof): is the optimum of curved/K/N/M/1 concentric?
usage: multistart.py N M K [starts]  -> one JSON line
Random starts over the whole reduced pose box (rho, psi, theta), Nelder-Mead on the side needed
(p1_search._float_side), compared with the closed-form concentric side s_C (Proposition C0)."""
import json, math, os, sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from p1_search import _float_side   # noqa: E402


def s_conc(N, M, K):
    L = N * M // math.gcd(N, M)
    if K < 0:
        R = math.asinh(math.sinh(.5) / math.sin(math.pi / N))
        h = math.atanh(math.cos(math.pi / L) * math.tanh(R))
        return 2 * math.atanh(math.sinh(h) * math.tan(math.pi / M))
    R = math.asin(math.sin(.5) / math.sin(math.pi / N))
    h = math.atan(math.cos(math.pi / L) * math.tan(R))
    return 2 * math.atan(math.sin(h) * math.tan(math.pi / M))


def main(N, M, K, starts=400):
    R = (math.asinh(math.sinh(.5) / math.sin(math.pi / N)) if K < 0
         else math.asin(math.sin(.5) / math.sin(math.pi / N)))
    f = lambda z: _float_side(z, N, M, K, R)
    rng = np.random.default_rng(12345)
    rmax = 2.0 if K < 0 else 1.2
    sC = s_conc(N, M, K)
    best, best_off = (1e9, None), (1e9, None)
    n_ok = 0
    for i in range(starts):
        # half the starts near the centre, half anywhere
        r0 = rng.uniform(0, 0.05) if i % 2 else rng.uniform(0, rmax)
        z = (r0, rng.uniform(0, math.pi / M), rng.uniform(0, 2 * math.pi / N))
        if f(z) >= 1e8:
            continue
        n_ok += 1
        for _ in range(3):
            r = minimize(f, z, method='Nelder-Mead', options=dict(xatol=1e-13, fatol=1e-15, maxiter=6000))
            z = r.x
        z = (abs(z[0]), z[1], z[2])
        if r.fun < best[0]:
            best = (r.fun, z)
        if z[0] > 1e-3 and r.fun < best_off[0]:
            best_off = (r.fun, z)
    return dict(id=f'curved/{K}/{N}/{M}/1', gcd=math.gcd(N, M), s_C=sC, starts=starts, feasible_starts=n_ok,
                best=best[0], best_rho=best[1][0], best_rel_vs_sC=best[0] / sC - 1,
                best_offcentre=best_off[0], offcentre_rho=None if best_off[1] is None else best_off[1][0],
                offcentre_rel_vs_sC=best_off[0] / sC - 1)


if __name__ == '__main__':
    a = sys.argv[1:]
    print(json.dumps(main(int(a[0]), int(a[1]), int(a[2]), int(a[3]) if len(a) > 3 else 400)), flush=True)
