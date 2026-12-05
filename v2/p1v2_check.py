"""Independent replay of a v2 certificate (does not import p1_search.py, fiv.py, p1v2_search.py or
local_lemma.py).

usage: p1v2_check.py CERT.gz [CERT.gz ...]

As ../p1_check.py (constants, upper pose, bracket width, tree coverage, leaf closure), except that the
root box is [r0, rho_hi] x [0, psi_hi] x [0, theta_hi] and the disc rho <= r0 is excluded by Lemma L:
  - N, M are integers >= 3 (polygon piece in polygon container), gcd(N, M) >= 2, K = +-1;
  - E(1) > 0 and E(cs_K(r0)) > 0 are evaluated here (lemma_terms, mpmath intervals at 256 bits; sn_K h and
    cs_K h from tn_K(s1/2) = sn_K(h) tan(pi/M), the formula certify.Geometry.container also uses, in a
    separate code path; cs_K R_N and sn_K R_N from certify.Geometry);
  - s1 < s_hi, and s_C < s_hi, i.e. E(1) < 0 at the side s_hi (so s_lo < s_C < s_hi);
  - every leaf's pair index lies in [0, N M).
The leaf replay uses p1_check.closes and p1_check.split_axis unchanged. Any exception while checking a
certificate counts as a failure of that certificate; the others are still checked.
"""
import gzip, json, math, os, sys, time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, HERE)
import p1_check as pc                         # noqa: E402  (the v1 independent checker)
rg, ct, iv, need = pc.rg, pc.ct, pc.iv, pc.need


def lemma_terms(K, N, M, s1, r0):
    """E(1), E(cs_K(r0)), cs_K(r0) of Lemma L for the container of side s1 (written apart from local_lemma.py)."""
    Ki = rg.I(K)
    half = rg.I(s1) / 2
    cM, sM = rg.cos_sin(rg.pi_iv() / M)
    snh = rg.snK(Ki, half) / rg.csK(Ki, half) * cM / sM        # sn_K h = tn_K(s/2) / tan(pi/M)
    csh = rg.sqrt_pos(1 - Ki * snh * snh)                      # cs_K h > 0
    geo = ct.Geometry(Fraction(K), N, M)
    X, Y = csh * geo.snR, snh * geo.csR
    d = math.gcd(N, M)
    cL = rg.cos_sin(rg.pi_iv() / (N * M // d))[0]
    c0 = rg.csK(Ki, rg.I(r0))
    dist = (c0 - 1) if K < 0 else (1 - c0)                     # |1 - c| on the c-range of [0, r0]
    eps = 1 if d == 2 else 0
    return 2 * (X * cL - Y), X * cL * (1 + c0) - eps * X * dist - 2 * c0 * Y, c0


def check(fn):
    t0 = time.time()
    with gzip.open(fn, 'rt') as f:
        head = json.loads(f.readline())
        leaves = [(int(p, 16), int(b)) for p, b in (ln.split() for ln in f)]
    N, M, K = head['N'], head['M'], head['K']
    need(all(type(v) is int for v in (N, M, K)) and N >= 3 and M >= 3, 'header: N, M must be integers >= 3')
    need(K in (-1, 1) and len(leaves) == head['leaves'], 'header')
    s1 = float.fromhex(head['s1'])
    r0 = float.fromhex(head['r0'])
    lo0, hi0 = ([float.fromhex(x) for x in b] for b in head['root'])
    wts = head['weights']
    iv.prec = 256
    # Lemma L on the disc rho <= r0
    need(math.gcd(N, M) >= 2, 'Lemma L needs gcd >= 2')
    need(0 < r0 < 1.0, 'r0 range')
    E1, E0, c0 = lemma_terms(K, N, M, s1, r0)
    need(E1.a > 0, 'Lemma L: E(1) not > 0 (s1 not below the concentric value)')
    need(E0.a > 0, 'Lemma L: E(cs_K(r0)) not > 0')
    need(K < 0 or c0.a > 0, 'Lemma L: cs_K(r0) not > 0')
    iv.prec = 256
    geo = ct.Geometry(Fraction(K), N, M)
    geo.container(s1)
    pi = rg.pi_iv()
    Ki = rg.I(K)
    # root box covers the rest of the domain
    need(lo0 == [r0, 0.0, 0.0], 'root lower corner is not (r0, 0, 0)')
    target = rg.snK(Ki, rg.I(s1) / 2) / rg.cos_sin(pi / M)[1]
    rho_ok = (rg.snK(Ki, rg.I(hi0[0])) - target).a > 0
    if K > 0:
        rho_ok = rho_ok and hi0[0] < 1.5
    need(rho_ok, 'rho_hi below R_c(s1)')
    need((rg.I(hi0[1]) - pi / M).a >= 0 and (rg.I(hi0[2]) - 2 * pi / N).a >= 0, 'angle range')
    walls = geo.walls
    cR, sR = geo.csR, geo.snR
    offs = [rg.cos_sin(pi / 2 + 2 * pi * k / N) for k in range(N)]
    # upper bound with the site certifier
    s_hi = float.fromhex(head['s_hi'])
    need(0 < Fraction(s1) < Fraction(s_hi), 'need 0 < s1 < s_hi')
    need(Fraction(s_hi) / Fraction(s1) - 1 < Fraction(21, 10**10), 'bracket wider than 2.1e-9')
    iv.prec = 256
    need(lemma_terms(K, N, M, s_hi, r0)[0].b < 0, 's_hi not above s_C (E(1) at s_hi not < 0)')
    up = ct.Geometry(Fraction(K), N, M)
    up.container(s_hi)
    pose = tuple(rg.I(float.fromhex(v)) for v in head['pose_xytheta'])
    for v in up.verts:
        w = ct.transform(up, pose, v)
        need(w[0].a > 0, 'upper: vertex outside the chart')
        for n in up.walls:
            need(ct.dot(n, w).b < 0, 'upper: vertex not strictly inside a wall')
    iv.prec = pc.PREC
    idx, nodes = 0, 0
    stack = [(lo0, hi0, 1)]
    while stack:
        lo, hi, p = stack.pop()
        nodes += 1
        need(idx < len(leaves), 'coverage: tree continues past the last leaf')
        q, pair = leaves[idx]
        if q == p:
            need(0 <= pair < N * M, f'leaf {p:x}: pair index out of range')
            k, j = divmod(pair, M)
            need(pc.closes(K, cR, sR, offs[k], walls[j], lo, hi), f'leaf {p:x} does not close')
            idx += 1
            continue
        dq, dp = q.bit_length(), p.bit_length()
        need(dq > dp and q >> (dq - dp) == p, f'coverage: no leaf under node {p:x}')
        a = pc.split_axis(lo, hi, wts)
        m = 0.5 * (lo[a] + hi[a])
        l1, h0 = list(lo), list(hi)
        h0[a] = m
        l1[a] = m
        stack.append((l1, hi, 2 * p + 1))
        stack.append((lo, h0, 2 * p))
    need(idx == len(leaves), 'unused leaves')
    print(f'{fn}: curved/{K}/{N}/{M}/1: certificate valid: no fit at s_lo={s1!r} (Lemma L for rho <= r0={r0!r}, '
          f'{len(leaves)} leaves for rho >= r0), fit at s_hi={s_hi!r}, s_lo < s_C < s_hi; {nodes} nodes, '
          f'{time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    bad = 0
    for fn in sys.argv[1:]:
        try:
            check(fn)
        except Exception as e:                # CertFail, or anything else: this certificate fails
            bad += 1
            print(f'{fn}: FAILED: {type(e).__name__}: {e}', flush=True)
    sys.exit(1 if bad else 0)
