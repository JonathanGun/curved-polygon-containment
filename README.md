# One regular polygon in a regular polygon of constant curvature

Proof package for the one-piece problems `curved/K/N/M/1` of [PolyPack](https://polypack.fly.dev): one regular N-gon of side 1 (or a disk of diameter 1) in the smallest regular M-gon (or disk) at constant curvature K.

**Read [proof.md](proof.md).** It proves, at every site curvature:

- **Theorem A**: every container has circumradius at least the piece's circumradius, attained when N | M and for disk containers.
- **Lemma B**: every container has apothem at least the piece's inradius, attained when M | N and for disk pieces (the site's existing bound; proof included).
- **Theorem C**: a closed form for the best concentric container, and its optimality for K > 0 when gcd(N, M) >= 3.

Together these settle 167 site problems the current bounds leave open (69 by Theorem A, 98 by Theorem C) and prove the site's bound is the optimum for 1,249 more (`theorem_cases.csv` lists every id). A rigorous interval branch-and-bound brackets 69 further cases at K = +-1 to relative width 2e-9; four triangle cases (K = -1, M = 4, 5, 6, 8) come with certificates (`certs/`) and an independent checker (`p1_check.py`). Open cases and a conjecture are stated in Section 8.

## What's new in v2 (2026-12-06)

- **Lemma L** (Section 9.2): for gcd(N, M) >= 2, a closed-form inequality that excludes every pose whose centre is within a small radius r0 of the container's centre, once the container is slightly below the concentric value s_C.
- **Proposition D′ and Table 9.2**: with Lemma L, the 14 gcd >= 2 cases that v1 listed as "to follow" are proved: s_lo <= s* <= s_C < s_hi with s_hi/s_lo - 1 < 2.1e-9, so the concentric value is optimal to within about 1e-9 (not exactly). This includes three K = -1, gcd >= 3 cases outside Theorem C, and three K = 1 cases that support Conjecture E.
- All 14 come with certificates (`v2/certs/`) and a new independent checker (`v2/p1v2_check.py`), which also checks s_C < s_hi in interval arithmetic. `v2/selftest.py` checks that tampered certificates are rejected.
- The v1 code, certificates and data are unchanged; the v2 code and data are in `v2/`. The changelog at the end of proof.md lists every change.

## New in v3 (2026-12-06): two pieces

[p2/proof-p2.md](p2/proof-p2.md) treats the two-piece problems `curved/K/N/M/2` with N odd:

- **Theorem 1** (by hand): a container holding two unit N-gons (N odd) has circumradius at least h_N = R_N + rho_N, the distance from a vertex to the opposite side. This holds for any number of pieces P >= 2.
- **Theorem 2** (by hand): for two pieces the bound is attained by two pieces glued along a side centred at the base point: always in a disk, and in an even-sided container exactly when that glued pair fits. In every odd-sided container the optimum is strictly larger.
- With a computer-assisted classification (Proposition 4, 256-bit intervals) this gives the **exact optimum of 474 site problems** (394 disk, 80 polygon containers; `p2/p2_cases.csv`). On 2026-12-06 the site had records for 10 of them, each within 1e-10 of the exact value.
- **`curved/-1/3/5/2`** (Proposition 3): proved to within 1.001e-9 by an interval branch-and-bound, with certificates (`p2/certs/`), an independent checker (`p2/p2_check.py`) and a tamper self-test (`p2/selftest.py`, 27 tampered certificates rejected).

Status of v3: checked by two independent AI reviews (mathematics, code), all findings fixed; not yet reviewed by a human mathematician.

### v3 checks

Same setup as above (`POLYPACK_CURVED`, `POLYPACK_RECORDS`, mpmath, numpy). Run from `p2/`:

```sh
cd p2
shasum -a 256 -c SHA256SUMS
python3 p2_check.py certs/*.npz                       # since v4: nine certificates, about 3.4 CPU-hours in all (see check.log)
python3 closed_form.py --records "$POLYPACK_RECORDS"  # Proposition 4 and the record comparison (see closed_form.log)
python3 selftest.py                                   # about 5 minutes (see selftest.log)
```

## New in v4 (2026-12-08): eight odd-sided two-piece cases bracketed

![Two unit triangles in odd-sided containers, K = -1 (top) and K = +1 (bottom)](p2/odd-M.png)

[p2/proof-p2.md](p2/proof-p2.md) version 2 extends Proposition 3 from `curved/-1/3/5/2` to the eight triangle cases `curved/±1/3/M/2` with M = 3, 5, 7, 9 (Table 6.1):

- K = -1 (M = 3, 5, 7, 9): the optimum is determined to within a relative 1.001e-9.
- K = 1 (M = 3, 5, 7, 9): within 1.001e-4. For M = 3, 5, gap 1e-6 did not finish in 3.5-3.9 hours; M = 7, 9 were not tried at 1e-6.
- For M = 7, 9 the site had no record as of 2026-12-08. The upper bounds are configurations computed with the site's solver, certified with the site's certifier (`p2/upper/`), and posted on 2026-12-08 as the site's first records.
- Seven new certificates in `p2/certs/`; checker, search and self-test code unchanged from v3. (v4 of this repo is version 2 of `p2/proof-p2.md`.)

Status of v4: checked by two independent AI reviews; not yet reviewed by a human mathematician. Replaying every P=2 certificate takes about 3.4 CPU-hours on a shared machine (`p2/check.log`).

Status of v1 and v2: v1 and the v2 additions were each checked by two independent AI reviewers; not yet reviewed by a human mathematician.

## Running the checks

The scripts use PolyPack's interval library and certifier (`python/curved/rigorous.py`, `certify.py`) from [sinkomr/PolyPack](https://github.com/sinkomr/PolyPack). Either copy this folder to `python/proofs/` inside a PolyPack checkout, or point to it:

```sh
git clone https://github.com/sinkomr/PolyPack
export POLYPACK_CURVED=$PWD/PolyPack/python/curved
export POLYPACK_RECORDS=$PWD/PolyPack/data/curved/records.json
pip install mpmath numpy scipy
python3 p1_check.py certs/cert_3_4_m1.gz certs/cert_3_5_m1.gz certs/cert_3_6_m1.gz certs/cert_3_8_m1.gz
python3 theorem_ids.py --records "$POLYPACK_RECORDS"
```

The M = 6 certificate takes about 15 minutes to replay; the others take seconds.

### v2 checks

The v2 scripts need the same setup (`POLYPACK_CURVED`, mpmath, numpy, scipy) and import `../p1_check.py` and `../p1_search.py`. Run them from `v2/`:

```sh
cd v2
shasum -a 256 -c certs/SHA256SUMS
python3 p1v2_check.py certs/*.gz     # replays the 14 certificates of Table 9.2, about 5 minutes in total (see check.log)
python3 selftest.py                  # tampered certificates must be rejected
```

Section 13 of proof.md lists every command.

Prepared by joegun. Code under the MIT licence (LICENSE).
