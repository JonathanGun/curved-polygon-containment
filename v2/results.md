# P = 1, gcd >= 2: Lemma L + branch-and-bound (v2, 2026-12-06)

Method for every row: Lemma L on the disc rho <= r0 (rigorous scalar check, local_lemma.py), interval branch-and-bound of ../p1_search.py on rho >= r0; certificate replayed by p1v2_check.py (column check, from check.log). s_lo is rounded down and s_hi up to 10 decimals; the exact values are the binary64 numbers in the certificates. s_C: closed form of Proposition C0 (display only). v1 boxes: the 2026-12-06 run of ../p1_search.py on the full box at the same s_lo (rerun2/); "budget" means it stopped unproved at 4e8 boxes. search / check: wall time on one shared core at nice 19. thm: already settled by Theorem A (cross-check).

| id | gcd | $s_C$ | $s_{\mathrm{lo}}$ | $s_{\mathrm{hi}}$ | $r_0$ | boxes | v1 boxes | search | check | thm |
|---|---:|---|---|---|---:|---:|---:|---:|---:|---|
| `curved/-1/3/9/1` | 3 | 0.4087419152859 | 0.4087419148 | 0.4087419157 | 5.46e-05 | 9,203 | 4.0e8 budget | 0.8 s | 7 s | A |
| `curved/-1/4/6/1` | 2 | 0.8561166647127 | 0.8561166638 | 0.8561166656 | 3.42e-05 | 25,453 | 4.0e8 budget | 1.0 s | 18 s |  |
| `curved/-1/4/10/1` | 2 | 0.4788282738685 | 0.4788282733 | 0.4788282744 | 3.54e-05 | 23,367 | 4.0e8 budget | 1.3 s | 17 s |  |
| `curved/-1/6/9/1` | 3 | 0.7712729498379 | 0.7712729490 | 0.7712729507 | 4.24e-05 | 17,895 | 4.0e8 budget | 1.4 s | 13 s |  |
| `curved/-1/6/10/1` | 2 | 0.6964320630099 | 0.6964320623 | 0.6964320638 | 2.99e-05 | 30,715 | 4.0e8 budget | 1.8 s | 25 s |  |
| `curved/-1/8/6/1` | 2 | 2.028031161660 | 2.0280311596 | 2.0280311637 | 1.98e-05 | 48,285 | 4.0e8 budget | 2.0 s | 33 s |  |
| `curved/-1/8/10/1` | 2 | 0.9409409089838 | 0.9409409080 | 0.9409409100 | 2.48e-05 | 38,405 | 4.0e8 budget | 2.5 s | 26 s |  |
| `curved/-1/8/12/1` | 4 | 0.7449618383111 | 0.7449618375 | 0.7449618391 | 3.63e-05 | 22,007 | 4.0e8 budget | 2.2 s | 15 s |  |
| `curved/-1/10/6/1` | 2 | 3.739075941277 | 3.7390759375 | 3.7390759451 | 9.76e-06 | 126,043 | 4.0e8 budget | 4.5 s | 87 s |  |
| `curved/-1/12/9/1` | 3 | 1.811257641488 | 1.8112576396 | 1.8112576433 | 2.23e-05 | 35,691 | 4.0e8 budget | 3.0 s | 24 s |  |
| `curved/-1/12/10/1` | 2 | 1.549511163343 | 1.5495111617 | 1.5495111649 | 1.66e-05 | 54,227 | 4.0e8 budget | 3.6 s | 42 s |  |
| `curved/1/4/6/1` | 2 | 0.7333986134323 | 0.7333986126 | 0.7333986142 | 4.72e-04 | 1,689 | 4.0e8 budget | 0.6 s | 1 s |  |
| `curved/1/4/10/1` | 2 | 0.4308507151263 | 0.4308507146 | 0.4308507156 | 7.78e-04 | 873 | 2.0e8 proved | 0.8 s | 1 s |  |
| `curved/1/6/10/1` | 2 | 0.6037848697935 | 0.6037848691 | 0.6037848704 | 3.08e-03 | 507 | 3.2e7 proved | 0.9 s | 0 s |  |
