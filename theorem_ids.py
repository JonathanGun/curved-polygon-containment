"""Classify every site problem curved/<K>/<N>/<M>/1 and list the ids each theorem settles.

usage: theorem_ids.py [--csv theorem_cases.csv] [--records PATH/records.json]

Domain (packages/spaces/src/piece-domains.ts): K in CURVED_KS (10 values), N in {0, 3..100}
(0 = disk of diameter 1), M in {0, 3..10, 12} (0 = disk container, scored by its diameter), P = 1.

Every decision that depends on a real-number inequality is made with the site's rigorous interval
library (python/curved/rigorous.py); an undecided inequality stops the script.

Categories (see proof.md, Section 2):
  no_piece        K > 0 and sqrt K >= 2 pi/N: the unit N-gon does not exist (rejected by the site).
  lemmaB          N = M, or N = 0 (disk piece), or M | N (M >= 3): s = side of the M-gon with apothem
                  rho_N. The site's existing one-piece bound; attained.
  thmA_disk       M = 0, N >= 3: container diameter 2 R_N. The site's existing bound; attained.
  thmA            N >= 3, M >= 3, N | M, N != M: container circumradius R_N. New.
  thmC            K > 0, N, M >= 3, gcd(N, M) >= 3, N does not divide M and M does not divide N:
                  tn_K(h) = cos(pi/L) tn_K(R_N), L = lcm(N, M). New.
  infeasible      K < 0 and the Lemma B bound already exceeds every regular M-gon (no container);
                  the site's bound is null. Not claimed here.
  open_*          everything else (coprime, gcd 2, K < 0 with gcd >= 3).
Values: closed forms evaluated with mpmath at 30 digits, written with 17 significant digits (informational).
"""
import argparse, csv, json, math, os, sys
from fractions import Fraction
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
for c in (os.environ.get('POLYPACK_CURVED', ''), os.path.join(here, '..', 'curved'),
          os.path.join(here, '..', '..', '..', 'vendor', 'PolyPack', 'python', 'curved')):
    if c and os.path.isfile(os.path.join(c, 'rigorous.py')):
        sys.path.insert(0, os.path.abspath(c)); break
import rigorous as rg  # noqa: E402

mp.dps = 30
KS = [-6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194,
      -1, -1e-6, 1e-6, 1, 1.225778283313099]
NS = [0] + list(range(3, 101))
MS = [0, 3, 4, 5, 6, 7, 8, 9, 10, 12]
PI = rg.pi_iv()


def fmtK(K):
    """formatCurvature (packages/spaces/src/ids.ts): integers plainly, otherwise Python's repr."""
    return str(int(K)) if float(K).is_integer() else repr(K)


def decide(x, what):
    """Sign of an interval; stop if undecided."""
    if x.a > 0: return 1
    if x.b < 0: return -1
    raise SystemExit(f'undecided: {what}')


def piece_exists(K, N):
    if K <= 0 or N == 0:
        return True     # disks: radius 1/2 < pi/(2 sqrt K) for every site K > 0 (K < pi^2)
    return decide((2 * PI / N) ** 2 - rg.I(K), f'piece K={K} N={N}') > 0


def container_exists_B(K, N, M):
    """K < 0: some regular M-gon has apothem >= rho_N  iff  |K| sn_K(rho_N)^2 tan(pi/M)^2 < 1.
    sn_K(rho_N) = tn_K(1/2)/tan(pi/N) (polygon) or sn_K(1/2) (disk). K > 0: always (proof.md, Lemma B)."""
    if K > 0:
        return True
    Ki = rg.I(K); half = rg.I(Fraction(1, 2))
    cM, sM = rg.cos_sin(PI / M)
    if N == 0:
        sn_rho = rg.snK(Ki, half)
    else:
        cN, sN = rg.cos_sin(PI / N)
        sn_rho = rg.snK(Ki, half) / rg.csK(Ki, half) * cN / sN
    return decide(1 - (-Ki) * (sn_rho * sM / cM) ** 2, f'container K={K} N={N} M={M}') > 0


# ---- closed forms (mpmath, informational)
def fns(K):
    a = mp.sqrt(abs(mpf(K)))
    if K < 0:
        return (lambda x: mp.sinh(a * x) / a, lambda x: mp.tanh(a * x) / a,
                lambda y: mp.asinh(a * y) / a, lambda y: mp.atanh(a * y) / a)
    return (lambda x: mp.sin(a * x) / a, lambda x: mp.tan(a * x) / a,
            lambda y: mp.asin(a * y) / a, lambda y: mp.atan(a * y) / a)


def radii(K, N):
    sn, tn, asn, atn = fns(K)
    if N == 0:
        return mpf(1) / 2, mpf(1) / 2
    return asn(sn(mpf(1) / 2) / mp.sin(mp.pi / N)), asn(tn(mpf(1) / 2) / mp.tan(mp.pi / N))


def side_from_apothem(K, M, h):
    sn, tn, asn, atn = fns(K); return 2 * atn(sn(h) * mp.tan(mp.pi / M))


def side_from_circumradius(K, M, Rc):
    sn, tn, asn, atn = fns(K); return 2 * asn(sn(Rc) * mp.sin(mp.pi / M))


def value(K, N, M, cat):
    R, rho = radii(K, N)
    if cat == 'lemmaB':
        return mpf(1) if N == M else side_from_apothem(K, M, rho)
    if cat == 'thmA_disk':
        return 2 * R
    if cat == 'thmA':
        return side_from_circumradius(K, M, R)
    if cat == 'thmC':
        sn, tn, asn, atn = fns(K); L = N * M // math.gcd(N, M)
        return side_from_apothem(K, M, atn(mp.cos(mp.pi / L) * tn(R)))
    return None


def classify(K, N, M):
    if not piece_exists(K, N):
        return 'no_piece'
    if N == M:
        return 'lemmaB'
    if M == 0:
        return 'thmA_disk'
    if N == 0 or N % M == 0:
        return 'lemmaB' if container_exists_B(K, N, M) else 'infeasible'
    if not container_exists_B(K, N, M):
        return 'infeasible'
    if M % N == 0:
        return 'thmA'
    g = math.gcd(N, M)
    if K > 0 and g >= 3:
        return 'thmC'
    return 'open_coprime' if g == 1 else ('open_gcd2' if g == 2 else 'open_gcd3_hyperbolic')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--csv', default=os.path.join(here, 'theorem_cases.csv'))
    ap.add_argument('--records')
    a = ap.parse_args()
    rows, counts = [], {}
    for K in KS:
        for N in NS:
            for M in MS:
                cat = classify(K, N, M)
                counts[cat] = counts.get(cat, 0) + 1
                v = value(K, N, M, cat)
                rows.append((f'curved/{fmtK(K)}/{N}/{M}/1', K, N, M, cat, '' if v is None else mp.nstr(v, 17)))
    with open(a.csv, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['id', 'K', 'N', 'M', 'category', 'optimal_s'])
        w.writerows(rows)
    for k in sorted(counts, key=lambda k: -counts[k]):
        print(f'{counts[k]:5d}  {k}')
    print(f'{len(rows):5d}  total (P = 1 problems)')
    if a.records:   # cross-check: every record is >= the theorem value, and equal within 1e-9 relative
        d = json.load(open(a.records))
        val = {r[0]: (r[4], r[5]) for r in rows}
        n = 0
        for r in d['records']:
            if not str(r.get('id', '')).endswith('/1') or r.get('score_cert') is None:
                continue
            cat, v = val[r['id']]
            if v:
                v = float(v); s = r['score_cert']; n += 1
                if not s >= v * (1 - 1e-15):     # v has 17 significant digits
                    raise SystemExit(f"record below theorem value: {r['id']} {s} {v}")
                print(f"record {r['id']:22s} {cat:10s} record {s:.12f} theorem {v:.12f} rel {s / v - 1:.1e}")
        print(f'{n} records compared, none below the theorem value')


if __name__ == '__main__':
    main()
