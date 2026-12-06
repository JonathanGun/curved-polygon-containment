"""Theorems 1 and 2 of proof-p2.md over the site's domain: classify every problem curved/K/N/M/2 with
N odd (3 <= N <= 99), and check the site records it covers.

usage: closed_form.py [--csv p2_cases.csv] [--records PATH/records.json]

Every decision is an inequality decided with the site's interval library (python/curved/rigorous.py,
256 bits); an undecided inequality stops the script. Values are printed from mpmath at 30 digits
(informational). The asin_K step checks that sn_K is increasing on the interval it uses. Categories:
  no_piece     K > 0 and sqrt K >= 2 pi/N: no unit N-gon (rejected by the site).
  beyond       K > 0 and cs_K(h_N) <= 0 (h_N >= pi/(2 sqrt K)): Theorem 1 is not claimed.
  exact_disk   M = 0: s* = 2 h_N (Theorem 2(a)).
  exact_poly   M even: the glued pair of Theorem 2(b) lies in the container with circumradius h_N
               (every vertex other than the two apexes strictly inside every wall, apexes strictly
               inside the walls not adjacent to their corner): s* = side_R(h_N).
  lower        otherwise (M odd, or M even and the glued pair does not fit): s* >= side_R(h_N).
For K < 0 every regular M-gon exists; for K > 0, h_N < pi/(2 sqrt K) makes the container with
circumradius h_N admissible (proof-p2.md, Section 5(b)).
"""
import argparse, csv, json, os, sys
from fractions import Fraction
from mpmath import mp, mpf, iv

here = os.path.dirname(os.path.abspath(__file__))
for c in (os.environ.get('POLYPACK_CURVED', ''), os.path.join(here, '..', 'curved'),
          os.path.join(here, '..', '..', '..', 'vendor', 'PolyPack', 'python', 'curved')):
    if c and os.path.isfile(os.path.join(c, 'rigorous.py')):
        sys.path.insert(0, os.path.abspath(c)); break
import rigorous as rg      # noqa: E402
import certify as ct       # noqa: E402

mp.dps = 30
KS = [-6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194,
      -1, -1e-6, 1e-6, 1, 1.225778283313099]
NS = list(range(3, 100, 2))
MS = [0, 3, 4, 5, 6, 7, 8, 9, 10, 12]
PI = rg.pi_iv()


def fmtK(K):
    return str(int(K)) if float(K).is_integer() else repr(K)


def sign(x, what):
    if x.a > 0: return 1
    if x.b < 0: return -1
    raise SystemExit(f'undecided: {what}')


def piece_data(K, N):
    """cs_K, sn_K of R_N, rho_N and h_N = R_N + rho_N (intervals)."""
    Ki = rg.I(K)
    half = rg.I(Fraction(1, 2))
    cN, sN = rg.cos_sin(PI / N)
    snR = rg.snK(Ki, half) / sN
    csR = rg.sqrt_pos(1 - Ki * snR * snR)
    snr = rg.snK(Ki, half) / rg.csK(Ki, half) * cN / sN          # tn_K(1/2) = sn_K(rho) tan(pi/N)
    csr = rg.sqrt_pos(1 - Ki * snr * snr)
    return csR, snR, csr, snr, csR * csr - Ki * snR * snr, snR * csr + csR * snr


def glued_pair_fits(K, N, M, csR, snR, csr, snr, csh, snh):
    """Theorem 2(b) placement in the M-gon with circumradius h_N: piece 1 centred at distance rho_N
    in the corner direction gamma = -pi/2 + pi/M, vertex 0 pointing along gamma; piece 2 its
    rotation by pi. Returns True if every non-apex vertex is strictly inside every wall and each apex
    strictly inside every wall not adjacent to its corner (decided in intervals)."""
    Ki = rg.I(K)
    cM, sM = rg.cos_sin(PI / M)
    tnRc = snh / csh
    tnh = tnRc * cM                                       # tn_K(h) = tn_K(R_c) cos(pi/M)
    cs_h = 1 / rg.sqrt_pos(1 + Ki * tnh * tnh)
    sn_h = tnh * cs_h
    walls = []
    for j in range(M):
        c, s = rg.cos_sin(-PI / 2 + 2 * PI * j / M)
        walls.append((-sn_h, cs_h * c, cs_h * s))
    geo = ct.Geometry(Fraction(K), N, M)
    ok = True
    for turn in (0, 1):
        g = -PI / 2 + PI / M + turn * PI
        cg, sg = rg.cos_sin(g)
        rho = asnK(K, snr)              # centre at distance rho_N in direction g: (x, y) = rho_N (cos g, sin g)
        pose = (rho * cg, rho * sg, g - PI / 2)
        apex_walls = {(M // 2 * turn) % M, (M // 2 * turn + 1) % M}
        for k, v in enumerate(geo.verts):
            w = ct.transform(geo, pose, v)
            for j, n in enumerate(walls):
                if k == 0 and j in apex_walls:
                    continue
                ok &= sign(-ct.dot(n, w), f'glued K={K} N={N} M={M} k={k} j={j}') > 0
    return ok


def asnK(K, y):
    """Interval x with sn_K(x) = y (sn_K increasing on the range used): a float guess widened until
    sn_K(lower end) < y < sn_K(upper end) is decided in intervals."""
    yf = float(y.a)
    import math
    sq = math.sqrt(abs(K))
    xf = (math.asinh(yf * sq) if K < 0 else math.asin(yf * sq)) / sq
    Ki = rg.I(K)
    for eps in (1e-30, 1e-25, 1e-20, 1e-15):
        lo, hi = rg.I(Fraction(xf) * (1 - Fraction(eps))), rg.I(Fraction(xf) * (1 + Fraction(eps)))
        # sn_K is increasing on [0, inf) for K < 0 and on [0, pi/(2 sqrt K)] for K > 0
        if K > 0 and not (Ki * hi * hi - (PI / 2) ** 2).b < 0:
            continue
        if (rg.snK(Ki, lo) - y).b < 0 and (rg.snK(Ki, hi) - y).a > 0:
            return iv.mpf([lo.a, hi.b])
    raise SystemExit('asnK failed')


def value(K, N, M):
    """mpmath value of the Theorem 1 bound (informational)."""
    k = mpf(K); q = mp.sqrt(abs(k))
    sn = (lambda x: mp.sinh(q * x) / q) if k < 0 else (lambda x: mp.sin(q * x) / q)
    asn = (lambda y: mp.asinh(q * y) / q) if k < 0 else (lambda y: mp.asin(q * y) / q)
    tn = (lambda x: mp.tanh(q * x) / q) if k < 0 else (lambda x: mp.tan(q * x) / q)
    R = asn(sn(mpf(1) / 2) / mp.sin(mp.pi / N))
    r = asn(tn(mpf(1) / 2) / mp.tan(mp.pi / N))
    h = R + r
    return 2 * h if M == 0 else 2 * asn(sn(h) * mp.sin(mp.pi / M))


def classify(K, N, M):
    if K > 0 and sign((2 * PI / N) ** 2 - rg.I(K), f'piece K={K} N={N}') < 0:
        return 'no_piece'
    csR, snR, csr, snr, csh, snh = piece_data(K, N)
    if K > 0 and sign(csh, f'hemisphere K={K} N={N}') < 0:
        return 'beyond'
    if M == 0:
        return 'exact_disk'
    if M % 2 == 0 and glued_pair_fits(K, N, M, csR, snR, csr, snr, csh, snh):
        return 'exact_poly'
    return 'lower'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--csv', default='p2_cases.csv')
    ap.add_argument('--records')
    a = ap.parse_args()
    rows, count = [], {}
    for K in KS:
        for N in NS:
            for M in MS:
                cat = classify(K, N, M)
                count[cat] = count.get(cat, 0) + 1
                val = '' if cat in ('no_piece', 'beyond') else mp.nstr(value(K, N, M), 17)
                rows.append((f'curved/{fmtK(K)}/{N}/{M}/2', fmtK(K), N, M, cat, val))
    with open(a.csv, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['id', 'K', 'N', 'M', 'category', 'value'])
        w.writerows(rows)
    for k in sorted(count):
        print(f'{k:12s} {count[k]}')
    if a.records:
        recs = {r['id']: r for r in json.load(open(a.records))['records']}
        by = {r[0]: r for r in rows}
        for pid, r in sorted(recs.items()):
            if pid in by and by[pid][4] not in ('no_piece', 'beyond') and 'score_cert' in r:
                v = mpf(by[pid][5])
                print(f"{pid:22s} {by[pid][4]:11s} record {r['score_cert']!r:22} bound {mp.nstr(v, 17):20s} "
                      f"record/bound - 1 = {mp.nstr(mpf(r['score_cert']) / v - 1, 3)}")


if __name__ == '__main__':
    main()
