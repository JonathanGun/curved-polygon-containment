"""Writes results.md (Table 9.2 of proof.md) from results/*.json, check.log and rerun2/ (box counts of the
2026-12-06 run of ../p1_search.py on the full box). The bounds are shown rounded outward (s_lo down, s_hi
up); the exact values are the binary64 numbers in the certificates. s_C is the closed form of
Proposition C0 at 40 digits (mpmath, display only, not part of the proof)."""
import glob, json, math, os, re
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
import mpmath as mp
mp.mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
Q = Decimal('1e-10')


def s_C(N, M, K):
    L = N * M // math.gcd(N, M)
    if K < 0:
        R = mp.asinh(mp.sinh(0.5) / mp.sin(mp.pi / N)); h = mp.atanh(mp.cos(mp.pi / L) * mp.tanh(R))
        return 2 * mp.atanh(mp.sinh(h) * mp.tan(mp.pi / M))
    R = mp.asin(mp.sin(0.5) / mp.sin(mp.pi / N)); h = mp.atan(mp.cos(mp.pi / L) * mp.tan(R))
    return 2 * mp.atan(mp.sin(h) * mp.tan(mp.pi / M))


def v1_boxes(v1):
    e = int(math.log10(v1['boxes']))
    return f"{v1['boxes'] / 10 ** e:.1f}e{e} {'proved' if v1['lower_proved'] else 'budget'}"


chk = {}
for ln in open(os.path.join(HERE, 'check.log')):
    m = re.search(r'curved/(\S+)/1: certificate valid.* (\d+)s$', ln)
    if m:
        chk['curved/' + m.group(1) + '/1'] = int(m.group(2))
rows = []
for fn in glob.glob(os.path.join(HERE, 'results', '*.json')):
    d = json.load(open(fn))
    v1 = json.load(open(os.path.join(HERE, 'rerun2', f"{d['N']}_{d['M']}_{d['K']}.json")))
    sc = s_C(d['N'], d['M'], d['K'])
    lo = Decimal(d['s_lower']).quantize(Q, rounding=ROUND_FLOOR)    # Decimal(float) is exact
    hi = Decimal(d['s_upper']).quantize(Q, rounding=ROUND_CEILING)
    thm = 'A' if d['M'] % d['N'] == 0 else ''
    rows.append((d['K'], d['N'], d['M'], f"| `{d['id']}` | {d['gcd']} | {mp.nstr(sc, 13, strip_zeros=False)} | {lo} | {hi} | "
                 f"{d['r0']:.2e} | {d['boxes']:,} | {v1_boxes(v1)} | {d['secs']:.1f} s | "
                 f"{chk.get(d['id'], '?')} s | {thm} |"))
rows.sort()
head = ("| id | gcd | $s_C$ | $s_{\\mathrm{lo}}$ | $s_{\\mathrm{hi}}$ | $r_0$ | boxes | v1 boxes | search | check | thm |\n"
        "|---|---:|---|---|---|---:|---:|---:|---:|---:|---|")
with open(os.path.join(HERE, 'results.md'), 'w') as f:
    f.write('# P = 1, gcd >= 2: Lemma L + branch-and-bound (v2, 2026-12-06)\n\n'
            'Method for every row: Lemma L on the disc rho <= r0 (rigorous scalar check, local_lemma.py), '
            'interval branch-and-bound of ../p1_search.py on rho >= r0; certificate replayed by p1v2_check.py '
            '(column check, from check.log). s_lo is rounded down and s_hi up to 10 decimals; the exact values '
            'are the binary64 numbers in the certificates. s_C: closed form of Proposition C0 (display only). '
            'v1 boxes: the 2026-12-06 run of ../p1_search.py on the full box at the same s_lo (rerun2/); '
            '"budget" means it stopped unproved at 4e8 boxes. search / check: wall time on one shared core at '
            'nice 19. thm: already settled by Theorem A (cross-check).\n\n' + head + '\n' + '\n'.join(r[3] for r in rows) + '\n')
print(open(os.path.join(HERE, 'results.md')).read())
