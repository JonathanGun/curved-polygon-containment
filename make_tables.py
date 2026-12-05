"""Rebuild Table 9.1, the 'to follow' list and the id lists of proof.md from rerun/*.json,
theorem_cases.csv, the site's records.json and check.log. Edits only the marked blocks of proof.md."""
import csv, glob, json, math, os, re
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
mp.dps = 30
REC = os.environ.get('POLYPACK_RECORDS', os.path.join(here, '..', '..', 'data', 'curved', 'records.json'))


def s_concentric(K, N, M):
    R = (mp.asinh(mp.sinh(.5) / mp.sin(mp.pi / N)) if K < 0 else mp.asin(mp.sin(.5) / mp.sin(mp.pi / N)))
    L = N * M // math.gcd(N, M)
    tn, atn, sn = (mp.tanh, mp.atanh, mp.sinh) if K < 0 else (mp.tan, mp.atan, mp.sin)
    x = mp.cos(mp.pi / L) * tn(R)
    if K < 0 and x >= mp.cos(mp.pi / M):
        return None
    h = atn(x)
    y = sn(h) * mp.tan(mp.pi / M)
    if K < 0 and y >= 1:
        return None
    return float(2 * atn(y))


def block(text, name, body):
    pat = re.compile(rf'(<!-- BEGIN {name} -->\n).*?(<!-- END {name} -->)', re.S)
    if not pat.search(text):
        text = text.replace(f'<!-- {name} -->', f'<!-- BEGIN {name} -->\n<!-- END {name} -->')
    return pat.sub(lambda m: m.group(1) + body + '\n' + m.group(2), text)


def main():
    allrec = json.load(open(REC))['records']
    recs = {r['id']: r.get('score_cert') for r in allrec}
    infeasible = {r['id'] for r in allrec if r.get('status') == 'infeasible'}
    checked = set()
    if os.path.exists(os.path.join(here, 'check.log')):
        for ln in open(os.path.join(here, 'check.log')):
            m = re.search(r'cert_(\d+)_(\d+)_m1\.gz: .*certificate valid', ln)
            if m:
                checked.add((int(m.group(1)), int(m.group(2)), -1))
    cat = {}
    with open(os.path.join(here, 'theorem_cases.csv')) as f:
        for row in csv.DictReader(f):
            cat[row['id']] = row['category']
    cases = [tuple(map(int, ln.split())) for ln in open(os.path.join(here, 'cases.txt')) if ln.strip()]
    rows, pending, nopose = [], [], []
    for N, M, K in cases:
        fn = os.path.join(here, 'rerun', f'{N}_{M}_{K}.json')
        r = None
        if os.path.exists(fn):
            for ln in open(fn):
                try:
                    r = json.loads(ln); break
                except ValueError:
                    pass
        if r and r.get('status', '').startswith('optimiser'):
            nopose.append((N, M, K)); continue
        if not (r and r.get('lower_proved') and r.get('upper_certified')):
            pending.append((N, M, K)); continue
        rows.append((N, M, K, r))
    rows.sort(key=lambda t: (t[2], t[0], t[1]))
    head = ('| id | $s_{\\mathrm{lo}}$ | $s_{\\mathrm{hi}}$ | record | boxes | time | gcd | concentric | vs $s_C$ | thm | cert |\n'
            '|---|---|---|---|---:|---:|---:|---|---|---|---|')
    lines = [head]
    for N, M, K, r in rows:
        pid = f'curved/{K}/{N}/{M}/1'
        rec = recs.get(pid)
        sc = s_concentric(K, N, M)
        lo, hi = r['s_lower'], r['s_upper']
        if rec is not None:
            if not rec >= lo: raise SystemExit(f'record below lower bound: {pid}')
        if sc is None:
            cmp_ = 'no concentric fit'
        elif lo <= sc <= hi:
            cmp_ = '$= s_C$'
        else:
            if not hi < sc: raise SystemExit(f'bracket above s_C: {pid}')   # concentric placements are placements
            cmp_ = f'$< s_C$ ({sc:.6f})'
        boxes = 2 * r['leaves'] - 1 if r.get('leaves') else r.get('boxes_final', r['boxes'])
        lines.append(f"| `{pid}` | {lo:.10f} | {hi:.10f} | {'' if rec is None else f'{rec:.10f}'} | {boxes:,} | "
                     f"{r['secs']:.0f} s | {math.gcd(N, M)} | {'yes' if r['rho'] < 1e-9 else 'no'} | {cmp_} | "
                     f"{ {'thmA': 'A', 'thmC': 'C', 'lemmaB': 'B'}.get(cat.get(pid), '')} | {'yes' if (N, M, K) in checked else ''} |")
    t = '\n'.join(lines)
    t += (f'\n\n{len(rows)} cases. Each $s_{{\\mathrm{{lo}}}}$ is proved by branch-and-bound and each $s_{{\\mathrm{{hi}}}}$ by the site '
          'certifier; where a record exists it lies in $[s_{\\mathrm{lo}}, \\infty)$, as it must. '
          '"boxes" counts the boxes of the final run (the search restarts after an optimiser improvement).')
    add = ('**Additional cases, to follow (not claimed).** These were run in the earlier floating-point version of this '
           'work but the rigorous search did not finish within the per-case limit of this version (10 to 15 minutes '
           'on one core); all have $\\gcd \\ge 2$, the slow situation of Section 11: '
           + (', '.join(f'`curved/{K}/{N}/{M}/1`' for N, M, K in pending) or 'none') + '.')
    if nopose:
        fmt = lambda L: ', '.join(f'`curved/{K}/{N}/{M}/1`' for N, M, K in L)
        listed = [c for c in nopose if f'curved/{c[2]}/{c[0]}/{c[1]}/1' in infeasible]
        other = [c for c in nopose if c not in listed]
        add += ' The floating-point optimiser finds no fitting pose for ' + fmt(nopose) + '.'
        if listed:
            add += ' The site lists ' + fmt(listed) + ' as infeasible.'
        if other:
            add += ' Feasibility of ' + fmt(other) + ' is not decided here.'
    # id lists
    groups = {'thmA': {}, 'thmC': {}}
    with open(os.path.join(here, 'theorem_cases.csv')) as f:
        for row in csv.DictReader(f):
            if row['category'] in groups:
                key = (int(row['N']), int(row['M']))
                groups[row['category']].setdefault(key, []).append(row['K'])
    ids = []
    for cat, title in (('thmA', 'Theorem A ($N \\mid M$, $N \\ne M$)'), ('thmC', 'Theorem C ($K > 0$, $\\gcd \\ge 3$, no divisibility)')):
        g = groups[cat]
        n = sum(len(v) for v in g.values())
        ids.append(f'*{title}: {n} problems.*\n\n| $(N, M)$ | curvatures $K$ |\n|---|---|')
        for (N, M) in sorted(g):
            ids.append(f'| ({N}, {M}) | {", ".join(g[(N, M)])} |')
        ids.append('')
    p = os.path.join(here, 'proof.md')
    text = open(p).read()
    text = block(text, 'TABLE 9.1', t)
    text = block(text, 'ADDITIONAL CASES', add)
    text = block(text, 'ID LISTS', '\n'.join(ids).rstrip())
    open(p, 'w').write(text)
    print(f'{len(rows)} proved, {len(pending)} to follow, {len(nopose)} without a pose')


if __name__ == '__main__':
    main()
