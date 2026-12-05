"""Self-test (not part of the proof): the checker must reject tampered certificates, the search must
not prove a bound above s_C, and Lemma L must hold at random float poses.
usage: selftest.py   (uses certs/cert_4_6_1.gz; writes temporary files to the system temp directory)"""
import gzip, json, math, os, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
import p1v2_check as chk, p1_check as pc, local_lemma as ll   # noqa: E401,E402
from p1_search import _float_side                              # noqa: E402
from multistart import s_conc                                  # noqa: E402

SRC = os.path.join(HERE, 'certs', 'cert_4_6_1.gz')


def tampered(edit):
    with gzip.open(SRC, 'rt') as f:
        head = json.loads(f.readline()); lines = f.read().splitlines()
    head, lines = edit(head, lines)
    with tempfile.NamedTemporaryFile(suffix='.gz', delete=False) as raw:
        with gzip.open(raw, 'wt') as f:
            f.write(json.dumps(head) + '\n' + ''.join(l + '\n' for l in lines))
    return raw.name


def must_fail(name, edit):
    fn = tampered(edit)
    try:
        chk.check(fn)
    except pc.CertFail as e:
        print(f'ok   rejected {name}: {e}')
        return
    finally:
        os.remove(fn)
    raise SystemExit(f'FAIL: accepted {name}')


def set_r0(h, l, f):
    h['r0'] = (float.fromhex(h['r0']) * f).hex(); h['root'][0][0] = h['r0']; return h, l


must_fail('r0 x 1.5 (root moved with it)', lambda h, l: set_r0(h, l, 1.5))
must_fail('r0 x 0.5 (root lower corner kept)', lambda h, l: (dict(h, r0=(float.fromhex(h['r0']) / 2).hex()), l))
must_fail('s1 above s_C', lambda h, l: (dict(h, s1=(float.fromhex(h['s_hi'])).hex()), l))
must_fail('one leaf dropped', lambda h, l: (dict(h, leaves=h['leaves'] - 1), l[:-1]))
must_fail('wrong pair on a leaf', lambda h, l: (h, l[:-1] + [l[-1].split()[0] + ' 0']))
must_fail('gcd 1 case label', lambda h, l: (dict(h, M=5), l))
must_fail('N negative', lambda h, l: (dict(h, N=-4), l))
must_fail('M = 0 (disk container)', lambda h, l: (dict(h, M=0), l))
must_fail('pair index = N*M', lambda h, l: (h, l[:-1] + [l[-1].split()[0] + f" {h['N'] * h['M']}"]))
must_fail('s_hi below s1', lambda h, l: (dict(h, s_hi=(float.fromhex(h['s1']) * (1 - 1e-12)).hex()), l))
must_fail('s_hi between s1 and s_C', lambda h, l: (dict(h, s_hi=(float.fromhex(h['s1']) * (1 + 1e-10)).hex()), l))

# Lemma L must refuse a container at or above the concentric side
for N, M, K in ((4, 6, 1), (6, 9, -1), (4, 10, -1)):
    sC = s_conc(N, M, K)
    assert not ll.local_ok(K, N, M, sC * (1 + 1e-9), 0.0), (N, M, K)
print('ok   Lemma L refuses s >= s_C')

# float check of Lemma L: a pose at distance r needs tn h >= Lambda(r) tn h_C
rng = np.random.default_rng(7)
worst = 1e9
for N, M, K in ((4, 6, 1), (4, 6, -1), (6, 9, -1), (8, 12, -1), (10, 6, -1), (4, 10, 1)):
    d, L = math.gcd(N, M), N * M // math.gcd(N, M)
    cs, sn, tn, atn = ((math.cosh, math.sinh, math.tanh, math.atanh) if K < 0 else (math.cos, math.sin, math.tan, math.atan))
    R = (math.asinh(math.sinh(.5) / math.sin(math.pi / N)) if K < 0 else math.asin(math.sin(.5) / math.sin(math.pi / N)))
    tC = math.cos(math.pi / L) * tn(R)
    for _ in range(4000):
        r = rng.uniform(0, 0.3)
        s = _float_side((r, rng.uniform(0, 2 * math.pi), rng.uniform(0, 2 * math.pi)), N, M, K, R)
        if s >= 1e8:
            continue
        # apothem of the M-gon of side s: tn(s/2) = sn(h) tan(pi/M)
        snh = tn(s / 2) / math.tan(math.pi / M)
        th_ = math.tanh(math.asinh(snh)) if K < 0 else math.tan(math.asin(snh))
        c = cs(r)
        lam = (1 + c) / (2 * c) - (abs(1 - c) / (2 * c * math.cos(math.pi / L)) if d == 2 else 0)
        worst = min(worst, th_ / (lam * tC) - 1)
print(f'ok   Lemma L float check: min tn h / (Lambda tn h_C) - 1 = {worst:.2e} (must be >= -1e-12)')
if worst < -1e-12:
    raise SystemExit('FAIL: Lemma L violated in floating point')
print('selftest passed')
