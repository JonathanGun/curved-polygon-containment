"""Embed an upper-bound configuration (the site record of the same problem, or a JSON file
{"size": s, "pieces": [{"x", "y", "theta"}, ...]}) in a p2_search certificate, as exact hex floats.
usage: attach_upper.py CERT.npz RECORDS.json|CONFIG.json"""
import json, sys
import numpy as np

fn, src = sys.argv[1], sys.argv[2]
d = dict(np.load(fn, allow_pickle=False))
head = json.loads(str(d['header']))
data = json.load(open(src))
if 'records' in data:
    pid = f"curved/{head['K']}/{head['N']}/{head['M']}/{head['P']}"
    data = next(r for r in data['records'] if r['id'] == pid)['config']
head['upper'] = dict(size=float(data['size']).hex(),
                     pieces=[{k: float(p[k]).hex() for k in ('x', 'y', 'theta')} for p in data['pieces']])
d['header'] = np.array(json.dumps(head))
np.savez_compressed(fn, **d)
print(fn, 'upper size', data['size'])
