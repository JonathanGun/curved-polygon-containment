# One regular polygon in a regular polygon of constant curvature

Proof package for the one-piece problems `curved/K/N/M/1` of [PolyPack](https://polypack.fly.dev): one regular N-gon of side 1 (or a disk of diameter 1) in the smallest regular M-gon (or disk) at constant curvature K.

**Read [proof.md](proof.md).** It proves, at every site curvature:

- **Theorem A**: every container has circumradius at least the piece's circumradius, attained when N | M and for disk containers.
- **Lemma B**: every container has apothem at least the piece's inradius, attained when M | N and for disk pieces (the site's existing bound; proof included).
- **Theorem C**: a closed form for the best concentric container, and its optimality for K > 0 when gcd(N, M) >= 3.

Together these settle 167 site problems the current bounds leave open (69 by Theorem A, 98 by Theorem C) and prove the site's bound is the optimum for 1,249 more (`theorem_cases.csv` lists every id). A rigorous interval branch-and-bound brackets 69 further cases at K = +-1 to relative width 2e-9; four triangle cases (K = -1, M = 4, 5, 6, 8) come with certificates (`certs/`) and an independent checker (`p1_check.py`). Open cases and a conjecture are stated in Section 8.

Status: checked by two independent AI reviewers; not yet reviewed by a human mathematician.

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

Section 13 of proof.md lists every command. The M = 6 certificate takes about 15 minutes to replay; the others take seconds.

Prepared by joegun. Code under the MIT licence (LICENSE).
