"""Self-test (not part of the proof).
1. p2_check.py must accept a small honest certificate and reject tampered copies of it.
2. The search must not prove a bound above a known optimum (curved/-1/3/4/2, Theorem 2).
3. Lemma W in floating point: from random points outside a unit triangle, the farthest vertex is at
   distance >= a (K = -1 and K = 1).
usage: selftest.py   (writes temporary files to the system temp directory; about 5 minutes)"""
import json, math, os, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p2_check as chk          # noqa: E402
import p2_search as srch        # noqa: E402

REC = json.load(open(os.path.join(chk._curved_root(), '..', '..', 'data', 'curved', 'records.json')))['records']
cfg5 = next(r for r in REC if r['id'] == 'curved/-1/3/5/2')['config']
TMP = tempfile.mkdtemp()


def make(s_lo, M=5, K=-1, cfg=cfg5):
    res = srch.bb(K, M, s_lo, 2e7, 1e-12)
    assert res['proved'], 'search did not prove the small test case'
    fn = os.path.join(TMP, 'base.npz')
    srch.write_cert(fn, K, M, s_lo, res)
    d = dict(np.load(fn))
    head = json.loads(str(d['header']))
    head['upper'] = dict(size=float(cfg['size']).hex(),
                         pieces=[{k: float(p[k]).hex() for k in ('x', 'y', 'theta')} for p in cfg['pieces']])
    d['header'] = np.array(json.dumps(head))
    return d


def write(d, name):
    fn = os.path.join(TMP, name + '.npz')
    np.savez_compressed(fn, **d)
    return fn


def edit_head(d, f):
    d = dict(d)
    h = json.loads(str(d['header']))
    f(h)
    d['header'] = np.array(json.dumps(h))
    return d


def must_fail(name, d, why):
    """The tampered certificate must be rejected, and by the check whose message contains `why`."""
    fn = write(d, 'bad')
    try:
        chk.check(fn)
    except chk.CertFail as e:
        if not any(x in str(e) for x in (why if isinstance(why, tuple) else (why,))):
            raise SystemExit(f'FAIL: {name} rejected for another reason ({e}), expected "{why}"')
        print(f'ok   rejected {name}: {e}', flush=True)
        return
    raise SystemExit(f'FAIL: accepted {name}')


def retarget(h):
    """Give the header a root box that passes the root-box check for its (possibly tampered) case, so
    that the tamper reaches the later checks."""
    root = srch.constants(h['K'], h['M'], float.fromhex(h['s_lo']))['root']
    h['root'] = [[float(x).hex() for x in b] for b in root]


base = make(cfg5['size'] * 0.97)
chk.check(write(base, 'good'))
print('ok   honest certificate accepted', flush=True)

codes = base['codes']
W = codes >= 3                                             # wall leaves: give each the other piece's vertex
c2 = codes.copy(); c2[W] = 3 + (codes[W].astype(int) - 3 + 15) % 30
must_fail('every wall leaf given the other piece', dict(base, codes=c2), 'does not close')
c2 = codes.copy(); c2[int(np.nonzero(W)[0][-1])] = 3 + 30  # no such wall code for M = 5
must_fail('a wall code out of range', dict(base, codes=c2), 'out of range')
c3 = codes.copy(); j = int(np.nonzero(codes == 2)[0][-1]); c3[j] = 0
must_fail('an overlap leaf relabelled as code 0', dict(base, codes=c3), 'does not close')
must_fail('one leaf code dropped', edit_head(dict(base, codes=codes[:-1]), lambda h: h.update(leaves=h['leaves'] - 1)), 'missing leaf codes')
must_fail('one leaf code added', edit_head(dict(base, codes=np.append(codes, codes[-1])), lambda h: h.update(leaves=h['leaves'] + 1)), 'unused leaf codes')
H = json.loads(str(base['header']))
bits = np.unpackbits(base['split']); k = int(np.nonzero(bits[:H['nodes']])[0][5]); bits[k] = 0
must_fail('one split bit cleared', dict(base, split=np.packbits(bits)), 'does not close')
bits = np.unpackbits(base['split'])
if len(bits) > H['nodes']:
    bits[H['nodes']] = 1
    must_fail('a padding bit set', dict(base, split=np.packbits(bits)), 'split bits')
must_fail('level sizes altered (total kept)', edit_head(base, lambda h: (h['level_sizes'].__setitem__(3, h['level_sizes'][3] + 2), h['level_sizes'].__setitem__(-1, h['level_sizes'][-1] - 2))), 'size mismatch')
nlast = H['level_sizes'][-1]                               # the last level is all leaves
must_fail('the last level dropped', edit_head(dict(base, codes=codes[:-nlast]), lambda h: h.update(nodes=h['nodes'] - nlast, leaves=h['leaves'] - nlast, level_sizes=h['level_sizes'][:-1])), 'tree continues')
must_fail('s_lo above s_hi (root box enlarged to match)', edit_head(base, lambda h: (h.update(s_lo=(cfg5['size'] * 1.001).hex()), retarget(h))), 's_lo < s_hi')
must_fail('s_lo raised by 2% (root box enlarged, tree kept)', edit_head(base, lambda h: (h.update(s_lo=(cfg5['size'] * 0.99).hex()), retarget(h))), 'does not close')
must_fail('s_lo raised by 2% (root box kept)', edit_head(base, lambda h: h.update(s_lo=(cfg5['size'] * 0.99).hex())), 'rho range')
must_fail('s_lo negative', edit_head(base, lambda h: h.update(s_lo=(-1.0).hex())), 's_lo')
must_fail('rho_A range shrunk', edit_head(base, lambda h: h['root'][1].__setitem__(0, (float.fromhex(h['root'][1][0]) * 0.9).hex())), 'rho range')
must_fail('rho_A range negative', edit_head(base, lambda h: h['root'][1].__setitem__(0, (-3 * math.pi / 2).hex())), 'root upper corner')
must_fail('psi_A range shrunk', edit_head(base, lambda h: h['root'][1].__setitem__(1, (math.pi / 5 * 0.999).hex())), 'psi_A range')
must_fail('theta_A range shrunk', edit_head(base, lambda h: h['root'][1].__setitem__(2, (2 * math.pi * 0.99).hex())), 'theta_A / psi_B range')
must_fail('psi_B range shrunk', edit_head(base, lambda h: h['root'][1].__setitem__(4, (2 * math.pi * 0.99).hex())), 'theta_A / psi_B range')
must_fail('theta_B range shrunk', edit_head(base, lambda h: h['root'][1].__setitem__(5, (2 * math.pi / 3 * 0.99).hex())), 'theta_B range')
must_fail('root lower corner moved', edit_head(base, lambda h: h['root'][0].__setitem__(0, (1e-3).hex())), 'lower corner')
must_fail('a root end not finite', edit_head(base, lambda h: h['root'][1].__setitem__(2, float('inf').hex())), 'root upper corner')
must_fail('M changed to 7 (root box adjusted)', edit_head(base, lambda h: (h.update(M=7), retarget(h))), ('upper', 'does not close'))
must_fail('K changed to +1 (root box adjusted)', edit_head(base, lambda h: (h.update(K=1), retarget(h))), ('upper', 'does not close'))
must_fail('N changed to 4', edit_head(base, lambda h: h.update(N=4)), 'header: case')
must_fail('upper pose: piece 1 moved', edit_head(base, lambda h: h['upper']['pieces'][1].update(x=(float.fromhex(h['upper']['pieces'][1]['x']) + 0.01).hex())), 'upper')
must_fail('upper size shrunk', edit_head(base, lambda h: h['upper'].update(size=(cfg5['size'] * (1 - 1e-6)).hex())), 'upper')

# 2. above the exact optimum of curved/-1/3/4/2 the search must fail
a = math.acosh(math.cosh(1) / math.cosh(0.5))
s_exact = 2 * math.asinh(math.sinh(a) * math.sin(math.pi / 4))
res = srch.bb(-1, 4, s_exact * (1 + 1e-4), 3e6, 1e-7)
assert not res['proved'], 'FAIL: search proved a bound above the optimum'
print(f"ok   search does not prove curved/-1/3/4/2 above s* (stopped after {res['nodes']} boxes, open box near "
      f"rho_A={res['open_box'][0][0]:.4f})", flush=True)

# 3. Lemma W in floating point
rng = np.random.default_rng(3)
for K in (-1, 1):
    cs, sn, acs = (math.cosh, math.sinh, math.acosh) if K < 0 else (math.cos, math.sin, math.acos)
    R = (math.asinh if K < 0 else math.asin)(sn(.5) / math.sin(math.pi / 3))
    av = acs(cs(1) / cs(.5))
    U = [np.array([cs(R), sn(R) * math.cos(t), sn(R) * math.sin(t)]) for t in (math.pi / 2 + 2 * math.pi * k / 3 for k in range(3))]
    worst = 1e9
    for _ in range(20000):
        r, t = rng.uniform(0, 1.2), rng.uniform(0, 2 * math.pi)
        X = np.array([cs(r), sn(r) * math.cos(t), sn(r) * math.sin(t)])
        inside = all(np.dot(np.cross(U[(e + 1) % 3], U[e]), X) < 0 for e in range(3))
        if inside:
            continue
        d = max(acs(min(1, max(-1, X[0] * u[0] + K * (X[1] * u[1] + X[2] * u[2])))) if K > 0 else
                acs(max(1, X[0] * u[0] + K * (X[1] * u[1] + X[2] * u[2]))) for u in U)
        worst = min(worst, d - av)
    print(f'ok   Lemma W float check K={K}: min over outside points of (farthest vertex - a) = {worst:.2e}')
    if worst < -1e-12:
        raise SystemExit('FAIL: Lemma W violated in floating point')
print('selftest passed')
