# One regular polygon in a regular polygon of constant curvature

**Abstract.** For the site's constant-curvature problems `curved/K/N/M/1` (one regular $N$-gon of side 1, or a disk of diameter 1, inside the smallest regular $M$-gon or disk centred at the base point), we prove three statements valid at every curvature $K \ne 0$ the site uses.

- **Theorem A.** Every container that holds the piece has circumradius at least $R_N$, the piece's circumradius. The bound is attained when $N \mid M$ and in a disk container.
- **Lemma B.** Every container that holds the piece has apothem at least $\rho_N$, the piece's inradius. The bound is attained when $M \mid N$ and for disk pieces. This is the site's existing one-piece bound; we include its proof.
- **Theorem C.** If the piece is centred at the container's centre, the best container has $\mathrm{tn}_K(h) = \cos(\pi/L)\mathrm{tn}_K(R_N)$, $L = \mathrm{lcm}(N, M)$. For $K > 0$ and $\gcd(N, M) \ge 3$ this concentric placement is optimal.

Theorem A (with $N \mid M$, $N \ne M$) settles 69 site problems and Theorem C settles 98 that the site's bounds leave open. Lemma B and the disk case of Theorem A prove optimality, with the site's own bound as the value, for 1249 more. For four $K = -1$ triangle problems ($M = 4, 5, 6, 8$; the case $M = 6$ is also Theorem A and serves as a cross-check) and further cases listed in Section 9, a rigorous interval branch-and-bound brackets the optimum to relative width $2 \cdot 10^{-9}$; the four triangle cases come with a certificate and an independent checker that replays both bounds. The remaining 1744 problems (coprime $N, M$; $\gcd = 2$; $K < 0$ with $\gcd \ge 3$) are not settled, and feasibility is not decided for all of them. Concentric placement is not optimal in general when $K < 0$: for `curved/-1/10/12/1` ($\gcd = 2$) Section 9 proves an off-centre optimum strictly below the concentric value. For $K > 0$ and $\gcd = 2$ we conjecture that the optimum is concentric (Section 8).

**New in v2: Lemma L and Proposition D′ (Section 9.2).** For $\gcd(N, M) \ge 2$, a closed-form inequality excludes every pose whose centre is within a small radius $r_0$ of the container's centre when the container is slightly below the concentric value $s_C$. With it, the branch-and-bound proves 14 further cases at $K = \pm 1$ (Table 9.2, all with certificates and an independent checker): in each, $s_{\mathrm{lo}} \le s^* \le s_C$ with $1 - s_{\mathrm{lo}}/s_C < 2.1 \cdot 10^{-9}$, so the concentric value is optimal to within about $10^{-9}$ (exact optimality is not claimed). Three of them ($K = -1$, $\gcd \ge 3$) lie outside Theorem C, and the three $K = 1$ cases are evidence for Conjecture E.

**Status.** Theorems A and C and Lemma B are proved in this document. Propositions D and D′ (Section 9) are computer-assisted; their arithmetic trusts only correctly rounded binary64 $+, -, \times$ (search) and mpmath's outward-rounded interval $+, -, \times, /, \sqrt{\ }$ and integer powers (certifier and checker), with every transcendental function evaluated as a power series with an explicit remainder bound. Not yet reviewed by a human mathematician. See the [changelog](#14-changelog).

**Credit.** Prepared by joegun.

## Contents

1. [Conventions](#1-conventions)
2. [Results](#2-results)
3. [Facts about the model](#3-facts-about-the-model)
4. [Proof of Theorem A](#4-proof-of-theorem-a)
5. [Proof of Lemma B](#5-proof-of-lemma-b)
6. [Concentric placements](#6-concentric-placements)
7. [Proof of Theorem C](#7-proof-of-theorem-c)
8. [Open cases and a conjecture](#8-open-cases-and-a-conjecture)
9. [Computer-assisted cases](#9-computer-assisted-cases)
10. [Site problems settled](#10-site-problems-settled)
11. [Remarks outside the proofs](#11-remarks-outside-the-proofs)
12. [References](#12-references)
13. [How to check](#13-how-to-check)
14. [Changelog](#14-changelog)

## 1. Conventions

These are the site's conventions (`docs/spaces/CURVED.md`).

**Space.** The complete simply connected surface $S_K$ of constant curvature $K \ne 0$. Every site curvature is non-zero: the ten values are $-6.519717439579256$, $-4.50521902808615$, $-3.4413111779836725$, $-2.3365290558829845$, $-1.1892985685754194$, $-1$, $-10^{-6}$, $10^{-6}$, $1$, $1.225778283313099$. We use the model

$$
S_K = \{ v \in \mathbb R^3 : \langle v, v\rangle = 1,\ v_0 > 0\}, \qquad \langle v, w\rangle = v_0 w_0 + K(v_1 w_1 + v_2 w_2),
$$

with base point $O = (1, 0, 0)$ and the Riemannian metric $\langle\cdot,\cdot\rangle/K$ on tangent spaces. For $K > 0$ this is an ellipsoid isometric to the sphere of radius $1/\sqrt K$, restricted to the open hemisphere around $O$; every admissible container, hence every piece, lies in it (CURVED.md). Write

$$
\mathrm{cs}_K(x) = \cos(\sqrt K x),\ \mathrm{sn}_K(x) = \frac{\sin(\sqrt K x)}{\sqrt K}\quad (K > 0), \qquad \mathrm{cs}_K(x) = \cosh(\sqrt{-K} x),\ \mathrm{sn}_K(x) = \frac{\sinh(\sqrt{-K} x)}{\sqrt{-K}}\quad (K < 0),
$$

and $\mathrm{tn}_K = \mathrm{sn}_K / \mathrm{cs}_K$. They satisfy $\mathrm{cs}_K^2 + K \mathrm{sn}_K^2 = 1$, $\mathrm{cs}_K' = -K \mathrm{sn}_K$ and $\mathrm{sn}_K' = \mathrm{cs}_K$. For a direction $u \in \mathbb R^2$, $|u| = 1$, the point at distance $x$ from $O$ in direction $u$ is $\mathrm{cs}_K(x) O + \mathrm{sn}_K(x)(0, u)$.

**Pieces.** A piece is a closed regular $N$-gon of geodesic side 1 ($N \ge 3$) or a closed disk of geodesic diameter 1 ($N = 0$). Its circumradius $R_N$ and inradius $\rho_N$ are given by $\mathrm{sn}_K(1/2) = \mathrm{sn}_K(R_N)\sin(\pi/N)$ and $\mathrm{tn}_K(1/2) = \mathrm{sn}_K(\rho_N)\tan(\pi/N)$; for a disk $R_0 = \rho_0 = 1/2$. At $K > 0$ a unit $N$-gon exists if and only if $\sqrt K < 2\pi/N$, and then $R_N < \pi/(2\sqrt K)$ (CURVED.md). The *standard piece* $P_0$ is centred at $O$ with vertex $k$ in direction $\pi/2 + 2\pi k/N$; every piece is $G P_0$ for an orientation-preserving isometry $G$. Throughout, statements about a unit $N$-gon at $K > 0$ assume that it exists.

**Container.** A closed regular $M$-gon ($M \ge 3$) centred at $O$ with walls of outward normal direction $\beta_j = -\pi/2 + 2\pi j/M$ at distance $h$ (the apothem) from $O$, side $s$, circumradius $R_c$; or ($M = 0$) a closed disk of radius $r$ centred at $O$, scored by its diameter $2r$. Wall $j$ is the line $\{n_j \cdot v = 0\}$ with the covector

$$
n_j = \bigl(-\mathrm{sn}_K(h), \mathrm{cs}_K(h)\cos\beta_j, \mathrm{cs}_K(h)\sin\beta_j\bigr),
$$

and the container is $C = \{v \in S_K : n_j \cdot v \le 0 \text{ for all } j\}$ ($\cdot$ is the Euclidean dot product of $\mathbb R^3$). For $K > 0$ the container must lie in the open hemisphere: $s < 2\pi/(M\sqrt K)$, $r < \pi/(2\sqrt K)$.

**The problem.** $s^*(K, N, M)$ is the infimum of the sizes ($s$, or $2r$ for $M = 0$) of containers that contain some piece. Containers centred at $O$ with the same orientation are nested and their size increases with $h$, with $R_c$ and with $r$ (Section 3, (d)). So $s^* \ge s_0$ follows once every container holding a piece is shown to have $h \ge h_0$ (or $R_c \ge R_0$). We write $\mathrm{side}_h(h)$ and $\mathrm{side}_R(R_c)$ for the side of the regular $M$-gon with apothem $h$ or circumradius $R_c$:

$$
\mathrm{tn}_K(\mathrm{side}_h(h)/2) = \mathrm{sn}_K(h)\tan(\pi/M), \qquad \mathrm{sn}_K(\mathrm{side}_R(R_c)/2) = \mathrm{sn}_K(R_c)\sin(\pi/M).
$$

**Labels.** As on the site's other proof pages, remarks labelled [CALC] rest on a computation and are outside the proofs of Theorems A and C and Lemma B. Propositions D and D′ are computer-assisted statements; Section 9 says exactly what the computer checks.

## 2. Results

**Theorem A (circumradius bound).** Let $K \ne 0$, $N \ge 3$, and let a closed regular $M$-gon ($M \ge 3$) or disk ($M = 0$) centred at $O$ contain a unit regular $N$-gon. Then its circumradius (for a disk, its radius) is at least $R_N$. If $N \mid M$ or $M = 0$, the bound is attained, so

$$
s^*(K, N, M) = \mathrm{side}_R(R_N) \quad (N \mid M), \qquad s^*(K, N, 0) = 2R_N .
$$

**Lemma B (inradius bound; the site's existing bound).** Let $K \ne 0$ and let a closed regular $M$-gon ($M \ge 3$) centred at $O$ contain a piece. Then its apothem is at least $\rho_N$. If $M \mid N$ or $N = 0$, the bound is attained whenever an admissible container with apothem $\rho_N$ exists, so then $s^*(K, N, M) = \mathrm{side}_h(\rho_N)$. If none exists ($K < 0$ and $\sqrt{-K} \mathrm{sn}_K(\rho_N)\tan(\pi/M) \ge 1$), no container holds the piece.

*Disk in disk* ($N = M = 0$, covered by neither statement): $s^* = 1$. A disk container holding the piece contains two points at distance 1, and by the triangle inequality through $O$ its radius is at least $1/2$; the piece itself is a container of diameter 1.

Lemma B is the bound `sizeOfT(piece.rho)` of the site's `curvedBound` (`packages/curved/src/kernel-finish.ts`), and the disk case of Theorem A is its `sizeOfT(piece.R)` for $M = 0$. The site uses them as lower bounds; here we give proofs and the matching constructions.

**Proposition C₀ (best concentric placement).** Let $K \ne 0$, $N, M \ge 3$ and $L = \mathrm{lcm}(N, M)$. Among placements with the piece centred at $O$, the smallest admissible container has apothem $h_C$ with

$$
\mathrm{tn}_K(h_C) = \cos(\pi/L)\mathrm{tn}_K(R_N),
$$

provided a container with this apothem exists (always for $K > 0$; for $K < 0$ when $\sqrt{-K}\mathrm{tn}_K(h_C) < \cos(\pi/M)$). Hence $s^* \le s_C := \mathrm{side}_h(h_C)$.

**Theorem C (concentric optimality for $K > 0$).** If $K > 0$, $N, M \ge 3$ and $\gcd(N, M) \ge 3$, then $s^*(K, N, M) = s_C$.

**Proposition D (computer-assisted).** For each case $(K, N, M)$ in Table 9.1, no piece fits in the regular $M$-gon of side $s_{\mathrm{lo}}$ and some piece fits in the one of side $s_{\mathrm{hi}}$, with $s_{\mathrm{hi}}/s_{\mathrm{lo}} - 1 < 2.1 \cdot 10^{-9}$. By the nesting of Section 1, no piece fits in any smaller container either, so $s_{\mathrm{lo}} \le s^* \le s_{\mathrm{hi}}$.

**Lemma L (local bound at the centre; Section 9.2).** Let $K \ne 0$, $d = \gcd(N, M) \ge 2$ and $L = \mathrm{lcm}(N, M)$. If a regular $N$-gon with circumradius $R_N$ whose centre is at distance $r$ from $O$ lies in the container with apothem $h$, then $\mathrm{tn}_K(h) \ge \Lambda_d(r)\mathrm{tn}_K(h_C)$, with $\Lambda_d$ given in Section 9.2 ($\Lambda_d(0) = 1$).

**Proposition D′ (computer-assisted).** For each case $(K, N, M)$ in Table 9.2 ($K = \pm 1$, $\gcd(N, M) \ge 2$), $s_{\mathrm{lo}} \le s^* \le s_C < s_{\mathrm{hi}}$ with $s_{\mathrm{lo}} < s_C$ and $s_{\mathrm{hi}}/s_{\mathrm{lo}} - 1 < 2.1 \cdot 10^{-9}$. So $s_C$ is optimal to within about $10^{-9}$ relative; exact optimality is not claimed.

**Conjecture E (concentric optimality for $K > 0$, $\gcd = 2$).** For $K > 0$ and $\gcd(N, M) = 2$, $s^*(K, N, M) = s_C$. At $K = 0$ concentric optimality for $\gcd \ge 2$ is part of the theorem of Dilworth and Mane [DM10]. For $K < 0$ the analogue is false (Section 8).

**Consequences for the site** (Section 10; every id is in `theorem_cases.csv`). Of the 9900 problems `curved/K/N/M/1`:

| Category | Problems | Status |
|---|---:|---|
| unit piece does not exist ($K > 0$, $\sqrt K \ge 2\pi/N$) | 1890 | rejected by the site |
| no container holds the piece (Lemma B) | 4850 | the site's bound is already null |
| Lemma B attained ($N = M$, $M \mid N$, disk pieces; includes 10 disk-in-disk) | 458 | value = the site's bound (up to its $10^{-12}$ safety deflation); proved here |
| Theorem A, disk container ($M = 0$) | 791 | value = the site's bound (same remark); proved here |
| **Theorem A, $N \mid M$, $N \ne M$** | **69** | **new** |
| **Theorem C, $K > 0$, $\gcd \ge 3$, no divisibility** | **98** | **new** |
| not settled: $\gcd(N, M) = 1$ | 1252 | Section 8 |
| not settled: $\gcd(N, M) = 2$ | 347 | Section 8; Conjecture E for $K > 0$ |
| not settled: $K < 0$, $\gcd(N, M) \ge 3$ | 145 | Section 8 |

"Not settled" includes problems that may be infeasible: Lemma B does not exclude them, but some (for example `curved/-1/4/3/1`, listed as infeasible by the site) admit no container. Propositions D and D′ cover individual problems at $K = \pm 1$ (Section 9); some of them are settled by Theorems A or C and serve as cross-checks (column "thm" of Tables 9.1 and 9.2).

## 3. Facts about the model

Isometries of $S_K$ are the linear maps of $\mathbb R^3$ preserving $\langle\cdot,\cdot\rangle$ and the sign of $v_0$ on $S_K$. Distance satisfies

$$
\text{(a)}\qquad \langle v, w\rangle = \mathrm{cs}_K(d(v, w)) \qquad (v, w \in S_K).
$$

*Proof.* Isometries act transitively on pairs of points at a given distance, and both sides are invariant. For $v = O$ and $w = \mathrm{cs}_K(x)O + \mathrm{sn}_K(x)(0, u)$, $\langle O, w\rangle = \mathrm{cs}_K(x)$. $\square$

For a covector $n$ let $q^*(n) = K n_0^2 + n_1^2 + n_2^2$. The covectors $n_j$ of Section 1 have $q^*(n_j) = K\mathrm{sn}_K(h)^2 + \mathrm{cs}_K(h)^2 = 1$. If $A$ is an isometry then $q^*(n A^{-1}) = q^*(n)$: in coordinates $w = (v_0, \sqrt{|K|}v_1, \sqrt{|K|}v_2)$, $\langle\cdot,\cdot\rangle$ is the diagonal form $\epsilon = \mathrm{diag}(1, \mathrm{sgn}K, \mathrm{sgn}K)$, and $q^*$ becomes $K$ times the dual form $\epsilon^{-1} = \epsilon$, which $A$ preserves.

**(b) Distance to a line.** Let $n$ be a covector with $q^*(n) = 1$, $\ell = \{v \in S_K : n \cdot v = 0\}$ a line, and $x \in S_K$ with $n \cdot x \le 0$ (at distance at most $\pi/(2\sqrt K)$ from $\ell$ if $K > 0$). Then $-n \cdot x = \mathrm{sn}_K(d(x, \ell))$.

*Proof.* Move $x$ to $O$ by an isometry $A$; $n A^{-1}$ again has $q^* = 1$ and $nA^{-1}\cdot O = n\cdot x$. Let the image line be at distance $\delta$ from $O$ with foot of the perpendicular in direction $u$. The covector $m = (-\mathrm{sn}_K(\delta), \mathrm{cs}_K(\delta) u)$ vanishes on the foot $F = \mathrm{cs}_K(\delta)O + \mathrm{sn}_K(\delta)(0, u)$ and on the direction $(0, u^\perp)$, which span the plane of the line, and has $q^*(m) = 1$. A covector of the line is determined up to a factor, and $q^* = 1$ fixes the factor up to sign. The sign is fixed by $n \cdot x \le 0$ (for $\delta > 0$). So $nA^{-1} = m$ and $-n\cdot x = \mathrm{sn}_K(\delta)$. $\square$

In particular, for the container of Section 1, $x$ lies on the inner side of wall $j$ at distance $\delta$ from it if and only if $n_j \cdot x = -\mathrm{sn}_K(\delta)$, and $C = \{v : n_j\cdot v \le 0\ \forall j\}$.

**(c) Convex hulls.** Let $Q$ be a geodesically convex polygon with corners $V_1, \dots, V_m$ (in the open hemisphere around $O$ if $K > 0$). Then

$$
Q = \Bigl\{ \frac{y}{\sqrt{\langle y, y\rangle}} : y = \sum_i \lambda_i V_i,\ \lambda_i \ge 0,\ \sum_i \lambda_i > 0 \Bigr\}.
$$

Here $\langle y, y\rangle > 0$ for every such $y$ (the cone over $Q$ lies in the cone $\{\langle y, y\rangle > 0, y_0 > 0\}$), and we write $\|y\| = \sqrt{\langle y, y\rangle}$.

*Proof.* The chart $p(v) = (v_1, v_2)/v_0$ (Beltrami–Klein for $K < 0$, gnomonic for $K > 0$) is a bijection onto its image that maps geodesics to straight lines (central projection of planes through the origin; CURVED.md, *Chart argument*). So $p(Q)$ is the Euclidean convex hull of the $p(V_i)$. The chart point of $y/\sqrt{\langle y,y\rangle}$ is $\sum_i \mu_i p(V_i)$ with $\mu_i = \lambda_i V_{i,0}/\sum_j \lambda_j V_{j,0}$, and every convex combination arises this way. $\square$

So the cone $\widehat Q = \{\lambda v : v \in Q, \lambda \ge 0\}$ over $Q$ is convex, and $Q = \widehat Q \cap S_K$.

**(d) Regular polygons.** For a regular $M$-gon centred at $O$ with apothem $h$, circumradius $R_c$ and side $s$, the right triangle (centre, edge midpoint, corner) gives $\mathrm{cs}_K(R_c) = \mathrm{cs}_K(h)\mathrm{cs}_K(s/2)$, $\mathrm{sn}_K(s/2) = \mathrm{sn}_K(R_c)\sin(\pi/M)$, $\mathrm{tn}_K(s/2) = \mathrm{sn}_K(h)\tan(\pi/M)$ and $\mathrm{tn}_K(h) = \mathrm{tn}_K(R_c)\cos(\pi/M)$. In the chart it is the Euclidean regular $M$-gon with circumradius $\mathrm{tn}_K(R_c)$ and apothem $\mathrm{tn}_K(h)$. Here $p(\mathrm{cs}_K(x)O + \mathrm{sn}_K(x)(0, u)) = \mathrm{tn}_K(x)u$, and rotations about $O$ act on the chart as Euclidean rotations. So $s$, $h$ and $R_c$ increase together, and containers with the same orientation are nested.

**(e) Points of a container are within $R_c$ of $O$.** If $x \in C$ (polygon container, corners $V_i$ at distance $R_c$ from $O$), then $d(O, x) \le R_c$.

*Proof.* By (c), $x = y/\|y\|$ with $y = \sum\lambda_i V_i$ and $\|y\|^2 = \sum_{i,l}\lambda_i\lambda_l \mathrm{cs}_K(d(V_i, V_l))$; also $\langle O, y\rangle = \mathrm{cs}_K(R_c)\sum\lambda_i$. For $K < 0$, $\mathrm{cs}_K \ge 1$ gives $\|y\| \ge \sum\lambda_i$, so $\mathrm{cs}_K(d(O, x)) = \langle O, y\rangle/\|y\| \le \mathrm{cs}_K(R_c)$. For $K > 0$, $\mathrm{cs}_K \le 1$ gives $\|y\| \le \sum\lambda_i$, and $\mathrm{cs}_K(R_c) > 0$; so $\mathrm{cs}_K(d(O, x)) \ge \mathrm{cs}_K(R_c)$. Since $\mathrm{cs}_K$ is increasing ($K < 0$) or decreasing ($K > 0$, on $[0, \pi/\sqrt K]$) in the distance, $d(O, x) \le R_c$. $\square$

## 4. Proof of Theorem A

Let the piece be $GP_0$ with centre $c = GO$. The vertices of $P_0$ are $u_k = \mathrm{cs}_K(R_N)O + \mathrm{sn}_K(R_N)(0, \hat e_k)$, $\hat e_k = e(\pi/2 + 2\pi k/N)$, so the vertices of the piece are $v_k = Gu_k = \mathrm{cs}_K(R_N)c + \mathrm{sn}_K(R_N)G(0, \hat e_k)$. Since $G$ is linear and $\sum_k \hat e_k = 0$ for $N \ge 2$, $\sum_k v_k = N\mathrm{cs}_K(R_N)c$. By (a),

$$
\sum_{k=0}^{N-1} \mathrm{cs}_K(d(O, v_k)) = \sum_k \langle O, v_k\rangle = N\mathrm{cs}_K(R_N)\langle O, c\rangle = N\mathrm{cs}_K(R_N)\mathrm{cs}_K(d(O, c)).
$$

For $K < 0$, $\mathrm{cs}_K \ge 1$, so the right-hand side is at least $N\mathrm{cs}_K(R_N)$. Some $k$ therefore has $\mathrm{cs}_K(d(O, v_k)) \ge \mathrm{cs}_K(R_N)$, that is, $d(O, v_k) \ge R_N$. For $K > 0$, $\mathrm{cs}_K(R_N) > 0$ (because $R_N < \pi/(2\sqrt K)$) and $\mathrm{cs}_K(d(O, c)) \le 1$, so the right-hand side is at most $N\mathrm{cs}_K(R_N)$. Some $k$ therefore has $\mathrm{cs}_K(d(O, v_k)) \le \mathrm{cs}_K(R_N)$, and again $d(O, v_k) \ge R_N$ (all distances are below $\pi/\sqrt K$ in the hemisphere).

That vertex lies in the container. By (e) its distance from $O$ is at most $R_c$ for a polygon, and by definition at most $r$ for a disk. So $R_c \ge R_N$ and $r \ge R_N$.

*Attainment.* If $M = 0$, the piece centred at $O$ has all vertices at distance $R_N$, so it lies in the disk of radius $R_N$ (a disk centred at $O$ is geodesically convex; for $K > 0$, $R_N < \pi/(2\sqrt K)$ keeps it admissible). If $N \mid M$, take the container with $R_c = R_N$ and place the piece at $O$, rotated so that vertex 0 is at a corner. Its vertices are then the corners $0, M/N, 2M/N, \dots$ of the container, and the piece, being the convex hull of its vertices, lies in the convex container. For $K > 0$ this container is admissible: $\mathrm{sn}_K(s/2) = \mathrm{sn}_K(R_N)\sin(\pi/M)$ with $\sqrt K R_N < \pi/2$ gives $\sqrt K s/2 < \pi/M$. By (d) the size is monotone in $R_c$, so $s^* = \mathrm{side}_R(R_N)$ and, for $M = 0$, $s^* = 2R_N$. $\square$

## 5. Proof of Lemma B

The piece contains the closed disk $D$ of radius $\rho_N$ about its centre $c$. For a polygon this is its inscribed disk: every side line is at distance $\rho_N$ from $c$, the polygon is the intersection of the closed half-planes of its sides containing $c$, and a point $x$ with $d(c, x) \le \rho_N$ is in each of them (otherwise the geodesic from $c$ to $x$ would meet the side line at distance $< \rho_N$ from $c$). For a disk piece, $D$ is the piece itself. So $D \subseteq C$, and every point at distance $\rho_N$ from $c$ lies on the inner side of every wall; hence $d(c, \ell_j) \ge \rho_N$ for each wall line $\ell_j$, and by (b),

$$
-n_j\cdot c \ge \mathrm{sn}_K(\rho_N) \quad \text{for every } j.
$$

($\mathrm{sn}_K$ is increasing on the distances involved, which for $K > 0$ are below $\pi/(2\sqrt K)$.)

The container is the union of the $M$ triangles $T_j = (O, V_j, V_{j+1})$, where $V_j, V_{j+1}$ are the corners on wall $j$. Choose $j$ with $c \in T_j$. By (c), $c = y/\|y\|$ with $y = aO + bV_j + b'V_{j+1}$, $a, b, b' \ge 0$. Since $n_j \cdot V_j = n_j\cdot V_{j+1} = 0$ and $n_j\cdot O = -\mathrm{sn}_K(h)$,

$$
-n_j\cdot c = \frac{a\mathrm{sn}_K(h)}{\|y\|},\qquad \|y\|^2 = a^2 + b^2 + b'^2 + 2(ab + ab')\mathrm{cs}_K(R_c) + 2bb'\mathrm{cs}_K(s).
$$

For $K < 0$ all the $\mathrm{cs}_K$ are $\ge 1$. For $K > 0$, $\mathrm{cs}_K(R_c) > 0$ (the container lies in the open hemisphere) and $b^2 + b'^2 + 2bb'\mathrm{cs}_K(s) \ge (b - b')^2 \ge 0$. In both cases $\|y\| \ge a$. Hence $\mathrm{sn}_K(\rho_N) \le -n_j\cdot c \le \mathrm{sn}_K(h)$, and $h \ge \rho_N$.

*Attainment.* If $N = M$ the piece is a container of side 1, so $s^* = 1$. If $M \mid N$, the outward side normals of the standard piece rotated by $\theta$ point in directions $\theta + \pi/2 + \pi/N + 2\pi k/N$. For a suitable $\theta$ every $(N/M)$-th of them equals a wall direction $\beta_j$. The container with $h = \rho_N$ then has exactly those $M$ side lines as walls, and the piece, the intersection of its $N$ side half-planes, lies in the intersection $C$ of $M$ of them. If $N = 0$, the disk of radius $1/2$ about $O$ lies in the container with $h = 1/2$: every wall line is at distance $h = 1/2$ from $O$, so a point $x$ with $d(O, x) \le 1/2$ is on the inner side of every wall (otherwise the geodesic from $O$ to $x$ would meet the wall line at distance $< h$ from $O$).

*When the container exists.* For $K < 0$, $\mathrm{tn}_K(s/2) = \mathrm{sn}_K(h)\tan(\pi/M)$ has a solution if and only if $\sqrt{-K}\mathrm{sn}_K(h)\tan(\pi/M) < 1$. Since every container holding the piece has $h \ge \rho_N$, no container exists when $\sqrt{-K}\mathrm{sn}_K(\rho_N)\tan(\pi/M) \ge 1$. For $K > 0$ the container with apothem $\rho_N$ is admissible: $\sqrt K\mathrm{sn}_K(\rho_N) < 1$ gives $\tan(\sqrt K s/2) < \tan(\pi/M)$. $\square$


## 6. Concentric placements

**Lemma 1 (chart reduction).** The unit $N$-gon centred at $O$ with orientation $\theta$ lies in the container with apothem $h$ if and only if the Euclidean regular $N$-gon $\widehat P_\theta$ (centre 0, circumradius $\mathrm{tn}_K(R_N)$, vertex $k$ in direction $\theta + \pi/2 + 2\pi k/N$) lies in the Euclidean regular $M$-gon $\widehat C$ (centre 0, apothem $\mathrm{tn}_K(h)$, wall normals $\beta_j$).

*Proof.* The chart $p$ is a bijection (3(c)). It maps the piece to $\widehat P_\theta$ and the container to $\widehat C$ (3(d)), so it preserves containment. $\square$

**Lemma 2 (Euclidean concentric placement).** Let $\widehat P_\theta$ have circumradius 1. Then $\widehat P_\theta \subseteq \widehat C$ if and only if $\mathrm{apothem}(\widehat C) \ge \max_{k, j}\cos(\alpha_k - \beta_j)$, $\alpha_k = \theta + \pi/2 + 2\pi k/N$. Moreover

$$
\min_\theta \max_{k, j} \cos(\alpha_k - \beta_j) = \cos(\pi/L), \qquad L = \mathrm{lcm}(N, M).
$$

*Proof.* Both polygons are convex, so containment holds if and only if every vertex $e(\alpha_k)$ satisfies $e(\alpha_k)\cdot e(\beta_j) \le \mathrm{apothem}$ for every $j$. Now $\alpha_k - \beta_j = \theta + \pi + 2\pi(k/N - j/M)$, and $k/N - j/M = (kM - jN)/(NM)$. As $k, j$ range over the integers, $kM - jN$ ranges over $\gcd(N, M)\mathbb Z$ (Bézout), so $k/N - j/M$ ranges over $\frac1L\mathbb Z$. The set of differences is therefore a coset $\theta' + \frac{2\pi}{L}\mathbb Z$, with $\theta'$ depending continuously on $\theta$. Every such coset has an element within $\pi/L$ of $0 \bmod 2\pi$, so the maximum of the cosines is at least $\cos(\pi/L)$. The coset $\pi/L + \frac{2\pi}{L}\mathbb Z$ gives exactly $\cos(\pi/L)$, and it is reached by a suitable $\theta$. $\square$

*Proof of Proposition C₀.* Scale Lemma 2 by $\mathrm{tn}_K(R_N)$ and apply Lemma 1. The concentric piece fits in the container with apothem $h$ for some $\theta$ if and only if $\mathrm{tn}_K(h) \ge \cos(\pi/L)\mathrm{tn}_K(R_N)$. The least such $h$ is $h_C$; it gives an admissible container under the stated condition, using 3(d): $\mathrm{tn}_K(h) = \mathrm{tn}_K(R_c)\cos(\pi/M)$, and for $K < 0$ a regular $M$-gon with apothem $h$ exists if and only if $\sqrt{-K}\mathrm{tn}_K(h) < \cos(\pi/M)$ (the ideal $M$-gon has Klein apothem $\cos(\pi/M)/\sqrt{-K}$). For $K > 0$ every $h < \pi/(2\sqrt K)$ is admissible ($\sqrt K\mathrm{sn}_K(h) < 1$, as at the end of Section 5), and $h_C < \pi/(2\sqrt K)$. $\square$

Special cases: if $N \mid M$ then $L = M$ and $\mathrm{tn}_K(h_C) = \cos(\pi/M)\mathrm{tn}_K(R_N)$, i.e. $R_c = R_N$ (Theorem A). If $M \mid N$ then $L = N$ and $\mathrm{tn}_K(h_C) = \cos(\pi/N)\mathrm{tn}_K(R_N) = \mathrm{tn}_K(\rho_N)$, i.e. $h_C = \rho_N$ (Lemma B).

## 7. Proof of Theorem C

Let $K > 0$, $d = \gcd(N, M) \ge 3$, and let a piece $G P_0$ lie in a container $C$ ($G$ an orientation-preserving isometry). We show that the concentric piece $R(\theta)P_0$ also lies in $C$ for some rotation $R(\theta)$ about $O$. Proposition C₀ then gives $s \ge s_C$, and with $s^* \le s_C$ the theorem follows.

Let $\varrho = \mathrm{diag}(1, \mathrm{Rot}(2\pi/d))$ be the rotation about $O$ by $2\pi/d$. Since $d \mid M$, $\varrho C = C$. Since $d \mid N$, $\varrho$ permutes the vertices $u_0, \dots, u_{N-1}$ of $P_0$. For each $i$, $\varrho^{-i}G\varrho^i P_0 = \varrho^{-i}GP_0 \subseteq \varrho^{-i}C = C$. Let

$$
\bar A = \frac1d\sum_{i=0}^{d-1}\varrho^{-i}G\varrho^{i}.
$$

Each $\varrho^{-i}G\varrho^i u_k$ lies in $C \subseteq \widehat C$. The cone $\widehat C$ is convex (3(c)), so $\bar A u_k \in \widehat C$ for every $k$.

*Computing $\bar A$.* Write $G = T R(\theta)$, where $T$ is the transvection along the geodesic from $O$ to the centre $c = GO$ and $R(\theta) = T^{-1}G$ fixes $O$, hence is a rotation about $O$. Let $c$ be at distance $r$ from $O$ in direction $e = (\cos\varphi, \sin\varphi)$. In coordinates (the formula of the site's certifier, `certify.transform`),

$$
T = \begin{pmatrix} \mathrm{cs}_K(r) & -K\mathrm{sn}_K(r)e^{\mathsf T} \\ \mathrm{sn}_K(r)e & I_2 + (\mathrm{cs}_K(r) - 1)ee^{\mathsf T}\end{pmatrix}.
$$

$R(\theta)$ commutes with $\varrho$, and $\varrho^{-i}T\varrho^i$ is the same matrix with $e$ replaced by $e_i = \mathrm{Rot}(-2\pi i/d)e$. For $d \ge 3$, $\sum_i e_i = 0$ and $\frac1d\sum_i e_ie_i^{\mathsf T} = \frac12 I_2$: the $d$ unit vectors are equally spaced, and $\frac1d\sum_i\cos^2(\varphi - 2\pi i/d) = \frac12 + \frac1{2d}\sum_i\cos(2\varphi - 4\pi i/d) = \frac12$ because $4\pi/d \not\equiv 0 \pmod{2\pi}$ for $d \ge 3$; the mixed term vanishes in the same way. Hence

$$
\bar A = \begin{pmatrix}\mathrm{cs}_K(r) & 0\\ 0 & \tfrac{1 + \mathrm{cs}_K(r)}{2} I_2\end{pmatrix} R(\theta).
$$

*Conclusion.* The centre $c$ lies in $C$, hence in the open hemisphere, so $0 < \mathrm{cs}_K(r) \le 1$. The vertex $u_k = (\mathrm{cs}_K(R_N), \mathrm{sn}_K(R_N)\hat e_k)$ of $P_0$ is mapped to

$$
\bar Au_k = \Bigl(\mathrm{cs}_K(r)\mathrm{cs}_K(R_N), \tfrac{1 + \mathrm{cs}_K(r)}{2}\mathrm{sn}_K(R_N)\mathrm{Rot}(\theta)\hat e_k\Bigr),
$$

a vector of $\widehat C$ with positive first coordinate. Its normalisation lies in $C$ (3(c)), and its chart point is $\lambda\mathrm{tn}_K(R_N)\mathrm{Rot}(\theta)\hat e_k$ with

$$
\lambda = \frac{1 + \mathrm{cs}_K(r)}{2\mathrm{cs}_K(r)} \ge 1 .
$$

The chart image $\widehat C$ of the container is convex and contains 0. So it also contains $\mathrm{tn}_K(R_N)\mathrm{Rot}(\theta)\hat e_k$ for every $k$, which are the chart images of the vertices of $R(\theta)P_0$. By convexity $R(\theta)P_0 \subseteq C$. $\square$

*Remarks.* (1) At $K = 0$, $T$ is a translation by $c$ and the average of its conjugates is the translation by $\frac1d\sum_i \mathrm{Rot}(-2\pi i/d)c = 0$ for every $d \ge 2$: this is the classical Minkowski-average argument that a concentric copy fits when $\gcd(N, M) \ge 2$. (2) For $K < 0$ the matrix is the same with $\mathrm{cs}_K(r) = \cosh(\sqrt{-K}r) \ge 1$, so $\lambda = (1 + \mathrm{cs}_K(r))/(2\mathrm{cs}_K(r)) \le 1$. The average is a *smaller* concentric polygon and the argument gives nothing. (3) For $d = 2$ (any $K \ne 0$), $\frac12\sum_i e_ie_i^{\mathsf T} = ee^{\mathsf T}$. The average maps the vertices to an affinely stretched polygon (in the chart: factor 1 along $e$, factor $1/\mathrm{cs}_K(r)$ perpendicular to $e$), which in general contains no rotated copy of $\widehat P$ of full size. The argument gives nothing here either.

## 8. Open cases and a conjecture

The 1744 problems not settled above are:

- **$\gcd(N, M) = 1$ (1252 problems).** At $K = 0$ this is the coprime case of Croft's problem, which Dilworth and Mane solve only partially, with a conjecture for the general case [DM10]. Firsching checked that conjecture numerically to about $10^{-10}$ for all $m, n \le 120$ [Fi15]. [CALC] In every coprime case of Table 9.1 the optimum is off-centre and $s^* < s_C$.
- **$\gcd(N, M) = 2$, any $K$ (347 problems)**, and **$K < 0$ with $\gcd(N, M) \ge 3$ (145 problems).** The averaging of Section 7 fails (Remarks 2 and 3).

Some of these problems are infeasible (no container holds the piece), but Lemma B does not show it; this page does not decide feasibility for them.

**Concentric placement fails for $K < 0$.** Table 9.1 contains `curved/-1/10/12/1` ($\gcd = 2$). Its proven upper bound $s_{\mathrm{hi}}$ (a pose with centre at distance about $0.095$ from $O$, checked by the site's certifier) is about $0.33\%$ below $s_C$. So for $K < 0$ the analogue of the Dilworth–Mane theorem is false. [CALC] Floating-point searches suggest the gap grows with $|K|$, and at strongly negative $K$ there are cases with $\gcd \ge 2$ (for example $K = -6.519717439579256$ with $(N, M) = (6, 9)$) where no concentric container exists at all but an off-centre one does. Other $K < 0$, $\gcd \ge 2$ cases in Table 9.1 have concentric optimisers (column "concentric"). For the eleven $K = -1$ cases of Table 9.2 the concentric value is now proved optimal to within about $10^{-9}$ ($s_{\mathrm{lo}} \le s^* \le s_C$, Proposition D′), not exactly.

**Conjecture E.** For $K > 0$ and $\gcd(N, M) = 2$, some optimal placement is concentric, so $s^* = s_C$ (Proposition C₀).

*Evidence.* The three $K = 1$, $\gcd = 2$ cases of Table 9.2, `curved/1/4/6/1`, `curved/1/4/10/1` and `curved/1/6/10/1`, are now proved to within about $10^{-9}$ of $s_C$: $s_{\mathrm{lo}} \le s^* \le s_C$ with $1 - s_{\mathrm{lo}}/s_C < 2.1 \cdot 10^{-9}$ (Proposition D′). This is not a proof of $s^* = s_C$; Remark 2 of Section 9.2 explains why Lemma L cannot give exactness here. [CALC] At $K = 1$ every $\gcd = 2$ case of Table 9.1 has $s^* = s_C$ within the bracket. Multistart floating-point searches over all poses (run during review, not part of the package scripts) found the concentric placement optimal for $(N, M) = (4, 6), (6, 4), (6, 8), (4, 10), (6, 10)$ at $K = 1$ and $(4, 6), (4, 10)$ at $K = 1.225778283313099$. At $K = 0$ the statement is part of the main theorem of [DM10], where the optimal polygons are concentric if and only if $\gcd(m, n) > 1$ (as stated in its abstract; we have not checked their proof). The averaging argument of Section 7 nearly works: for $K > 0$ the obstruction is only the anisotropy of Remark 3.

## 9. Computer-assisted cases

### 9.1 Branch-and-bound on the full pose box

**Method.** For a case $(K, N, M)$ with $K = \pm1$:

1. *Candidate (untrusted).* A floating-point optimiser finds a pose and the side $s_{\mathrm{opt}}$ it needs. Set $s_{\mathrm{lo}} = s_{\mathrm{opt}}(1 - 10^{-9})$ and $s_{\mathrm{hi}} = s_{\mathrm{opt}}(1 + 10^{-9})$, rounded to binary64.
2. *Upper bound.* The pose, as exact binary64 numbers $(x, y, \theta)$, is checked with the site's own certifier (`python/curved/certify.py`: `Geometry`, `transform`; 256-bit mpmath intervals, transcendental functions from series with remainders in `rigorous.py`). Every vertex must have $v_0 > 0$ and $n_j \cdot v < 0$ strictly for every wall of the container of side $s_{\mathrm{hi}}$.
3. *Lower bound.* Interval branch-and-bound over all poses shows that no piece lies in the container of side $s_{\mathrm{lo}}$.

**Pose space and symmetry.** A piece is $G P_0$, $G = T(c)R(\theta)$, with centre $c = \mathrm{cs}_K(\rho)O + \mathrm{sn}_K(\rho)(0, e(\psi - \pi/2))$. Then $\cos\varphi = \sin\psi$ and $\sin\varphi = -\cos\psi$ hold exactly, with no rounding of $\pi/2$. Three reductions apply:

- The piece is invariant under rotation by $2\pi/N$ about its centre, so $\theta \in [0, 2\pi/N]$.
- The container's dihedral symmetry group maps every centre direction into the sector between two adjacent symmetry axes, $\varphi \in [-\pi/2, -\pi/2 + \pi/M]$, i.e. $\psi \in [0, \pi/M]$. A reflected piece is again a unit regular $N$-gon, with some orientation.
- The centre lies in the container, so $\rho \le R_c(s_{\mathrm{lo}})$ by 3(e).

The root box is $[0, \rho_{\max}] \times [0, \psi_{\max}] \times [0, \theta_{\max}]$. Its upper ends are binary64 numbers proved to be at least $R_c(s_{\mathrm{lo}})$, $\pi/M$ and $2\pi/N$.

**The test.** A piece lies in the closed container if and only if every vertex does (convexity), that is, $n_j\cdot Gu_k \le 0$ for all $k, j$ (3(b)). There are no pairs of pieces, so no non-overlap test is needed. A box is discarded when, for some pair $(k, j)$, an interval enclosure of $f_{kj} = n_j \cdot T(c)R(\theta)u_k$ over the box has a lower end $> 0$: then on the whole box vertex $k$ is strictly outside wall $j$. Otherwise the box is bisected in the coordinate with the largest weighted width (weights $1, 0.6, 0.6$ for $\rho, \psi, \theta$) at its binary64 midpoint. The enclosure is the better of the natural interval extension and the mean-value form $f(m) + \sum_i g_i(B)[-r_i, r_i]$, where $m$ is the midpoint, $r_i$ the half-widths and $g_i(B)$ enclosures of $\partial f/\partial z_i$ over the box $B$.

**Arithmetic.** Search (`p1_search.py`, `fiv.py`): numpy binary64 intervals. Each $+, -, \times$ is widened outward by $10^{-14}|x| + 10^{-300}$, which exceeds the correctly rounded operation's error (at most $2^{-53}|x|$, or $2^{-1075}$ for subnormals). No library function is applied to an interval. $\cos, \sin, \cosh, \sinh$ and $\mathrm{cs}_K - 1$ are the series $C(t) = \sum(-t)^k/(2k)!$, $S(t) = \sum(-t)^k/(2k+1)!$, $V(t) = \sum(-t)^k/(2k+2)!$ of the site's `rigorous.py`, summed by Horner's rule in interval arithmetic, plus the tail bound $2|t|^n/(f + 2n)!$ (valid once $|t| \le (f + 2n + 1)(f + 2n + 2)/2$). The constants (wall covectors, $\mathrm{cs}_K(R_N)$, $\mathrm{sn}_K(R_N)$, $\cos$ and $\sin$ of $\pi/2 + 2\pi k/N$, $\pi$) are computed by the site's `certify.Geometry` and `rigorous.py` at 256 bits and rounded outward to binary64. The derivatives in the mean-value form are hand-coded from $\mathrm{cs}_K' = -K\mathrm{sn}_K$, $\mathrm{sn}_K' = \mathrm{cs}_K$, $\partial_\psi(\cos\varphi, \sin\varphi) = (-\sin\varphi, \cos\varphi)$.

**Certificates.** For the four headline cases the search writes every discarded box (leaf), with its bisection path and the pair $(k, j)$ that discards it, in depth-first order, together with $s_{\mathrm{hi}}$ and the certified pose. `p1_check.py` replays a certificate without the search code (`p1_search.py` and `fiv.py` are not imported). It:

- recomputes the constants and checks the root box with the site's `rigorous.py`/`certify.py`;
- re-certifies the stored pose at $s_{\mathrm{hi}}$ with the site's `certify.transform` and checks $s_{\mathrm{hi}}/s_{\mathrm{lo}} - 1 < 2.1 \cdot 10^{-9}$ in exact rational arithmetic;
- regenerates the bisection tree from the rule above and checks that the leaves tile the root box exactly;
- checks each leaf with its stated pair, in mpmath interval arithmetic at 80 bits (only $+, -, \times, /, \sqrt{\ }$ trusted; series from `rigorous.py`). The enclosure is the natural extension and mean-value form, with the gradient from forward-mode automatic differentiation (only $\mathrm{cs}_K' = -K\mathrm{sn}_K$, $\mathrm{sn}_K' = \mathrm{cs}_K$, $\cos' = -\sin$, $\sin' = \cos$ are entered by hand). A leaf that does not close is split further, up to three levels. Every check raises an exception on failure (no `assert`, so `python -O` cannot skip it).

The search and the checker share a trusted base: the site's `certify.Geometry` (wall covectors, piece vertices) and the series of `rigorous.py`.

**Table 9.1.** Cases proved by `p1_search.py` with the rigorous arithmetic above. Columns:

- $s_{\mathrm{lo}}$ / $s_{\mathrm{hi}}$: the proven bracket.
- record: the site's certified record, if any.
- boxes: number of boxes in the final branch-and-bound run.
- time: wall time of the whole case on one core at `nice -n 15`.
- concentric: whether the optimiser's pose has its centre at $O$ ($\rho < 10^{-9}$).
- vs $s_C$: comparison with Proposition C₀.
- thm: the theorem of this page that already settles the case, if any (a cross-check).
- cert: certificate replayed by `p1_check.py`.

<!-- BEGIN TABLE 9.1 -->
| id | $s_{\mathrm{lo}}$ | $s_{\mathrm{hi}}$ | record | boxes | time | gcd | concentric | vs $s_C$ | thm | cert |
|---|---|---|---|---:|---:|---:|---|---|---|---|
| `curved/-1/3/4/1` | 0.9999999990 | 1.0000000010 | 1.0000000001 | 2,909 | 17 s | 1 | no | $< s_C$ (1.307783) |  | yes |
| `curved/-1/3/5/1` | 0.8430234932 | 0.8430234948 | 0.8430234941 | 1,547 | 1 s | 1 | no | $< s_C$ (0.905865) |  | yes |
| `curved/-1/3/6/1` | 0.5929828556 | 0.5929828568 | 0.5929828562 | 837,457 | 9 s | 3 | yes | $= s_C$ | A | yes |
| `curved/-1/3/7/1` | 0.5552291378 | 0.5552291389 |  | 5,975 | 1 s | 1 | no | $< s_C$ (0.587072) |  |  |
| `curved/-1/3/8/1` | 0.4895547706 | 0.4895547716 | 0.4895547711 | 3,107 | 7 s | 1 | no | $< s_C$ (0.503036) |  | yes |
| `curved/-1/3/10/1` | 0.3836149127 | 0.3836149135 |  | 12,077 | 7 s | 1 | no | $< s_C$ (0.393090) |  |  |
| `curved/-1/3/12/1` | 0.3102220544 | 0.3102220550 |  | 819,385 | 9 s | 3 | yes | $= s_C$ | A |  |
| `curved/-1/4/5/1` | 0.9797613997 | 0.9797614017 | 0.9797614008 | 4,443 | 6 s | 1 | no | $< s_C$ (1.167393) |  |  |
| `curved/-1/4/7/1` | 0.7118298940 | 0.7118298954 |  | 6,401 | 2 s | 1 | no | $< s_C$ (0.734230) |  |  |
| `curved/-1/4/8/1` | 0.5568086234 | 0.5568086245 | 0.5568086240 | 523,455 | 16 s | 4 | yes | $= s_C$ | A |  |
| `curved/-1/4/9/1` | 0.5274146011 | 0.5274146022 |  | 5,191 | 2 s | 1 | no | $< s_C$ (0.546517) |  |  |
| `curved/-1/5/4/1` | 2.2540102545 | 2.2540102590 | 2.2540102568 | 4,325 | 2 s | 1 | no | $< s_C$ (2.644354) |  |  |
| `curved/-1/5/6/1` | 0.9748600849 | 0.9748600869 | 0.9748600860 | 5,973 | 7 s | 1 | no | $< s_C$ (1.117013) |  |  |
| `curved/-1/5/7/1` | 0.8881446490 | 0.8881446507 |  | 2,199 | 2 s | 1 | no | $< s_C$ (0.904825) |  |  |
| `curved/-1/5/8/1` | 0.7545099967 | 0.7545099982 | 0.7545099975 | 6,561 | 2 s | 1 | no | $< s_C$ (0.765752) |  |  |
| `curved/-1/5/9/1` | 0.6530319977 | 0.6530319990 |  | 12,123 | 2 s | 1 | no | $< s_C$ (0.666135) |  |  |
| `curved/-1/5/12/1` | 0.4805036954 | 0.4805036963 |  | 1,211,751 | 25 s | 1 | no | $< s_C$ (0.483117) |  |  |
| `curved/-1/6/4/1` | 4.2524598588 | 4.2524598673 | 4.2524598632 | 3,424,259 | 29 s | 2 | yes | $= s_C$ |  |  |
| `curved/-1/6/5/1` | 1.7821228395 | 1.7821228431 | 1.7821228414 | 5,067 | 2 s | 1 | no | $< s_C$ (1.939611) |  |  |
| `curved/-1/6/7/1` | 0.9767844751 | 0.9767844770 |  | 11,875 | 11 s | 1 | no | $< s_C$ (1.095889) |  |  |
| `curved/-1/6/8/1` | 0.9053378869 | 0.9053378887 | 0.9053378878 | 1,220,787 | 17 s | 2 | yes | $= s_C$ |  |  |
| `curved/-1/7/5/1` | 2.4697848803 | 2.4697848852 |  | 923,930 | 16 s | 1 | no | $< s_C$ (2.618405) |  |  |
| `curved/-1/7/6/1` | 1.5824311104 | 1.5824311135 |  | 557,766 | 9 s | 1 | no | $< s_C$ (1.690926) |  |  |
| `curved/-1/7/8/1` | 0.9786943196 | 0.9786943216 |  | 453,096 | 10 s | 1 | no | $< s_C$ (1.086824) |  |  |
| `curved/-1/7/9/1` | 0.9257518215 | 0.9257518233 |  | 879,884 | 16 s | 1 | no | $< s_C$ (0.934082) |  |  |
| `curved/-1/7/10/1` | 0.8156867624 | 0.8156867640 |  | 11,857 | 3 s | 1 | no | $< s_C$ (0.821883) |  |  |
| `curved/-1/7/12/1` | 0.6633810616 | 0.6633810629 |  | 10,365 | 3 s | 1 | no | $< s_C$ (0.666100) |  |  |
| `curved/-1/8/5/1` | 3.9201127319 | 3.9201127398 | 3.9201127359 | 319,544 | 16 s | 1 | no | $< s_C$ (4.630747) |  |  |
| `curved/-1/8/7/1` | 1.4787517103 | 1.4787517133 |  | 7,177 | 2 s | 1 | no | $< s_C$ (1.560404) |  |  |
| `curved/-1/8/9/1` | 0.9814006166 | 0.9814006186 |  | 181,167 | 6 s | 1 | no | $< s_C$ (1.083393) |  |  |
| `curved/-1/9/6/1` | 2.4252310495 | 2.4252310543 |  | 1,415,149 | 23 s | 3 | yes | $= s_C$ |  |  |
| `curved/-1/9/7/1` | 1.8311455606 | 1.8311455642 |  | 6,159 | 3 s | 1 | no | $< s_C$ (1.860462) |  |  |
| `curved/-1/9/8/1` | 1.4132324065 | 1.4132324093 |  | 7,339 | 12 s | 1 | no | $< s_C$ (1.479849) |  |  |
| `curved/-1/9/10/1` | 0.9850103060 | 0.9850103080 |  | 33,581 | 18 s | 1 | no | $< s_C$ (1.082787) |  |  |
| `curved/-1/9/12/1` | 0.8548090009 | 0.8548090027 |  | 885,449 | 23 s | 3 | yes | $= s_C$ |  |  |
| `curved/-1/10/7/1` | 2.1798038575 | 2.1798038618 |  | 21,563 | 3 s | 1 | no | $< s_C$ (2.247965) |  |  |
| `curved/-1/10/8/1` | 1.6971310652 | 1.6971310686 |  | 2,387,711 | 51 s | 2 | yes | $= s_C$ |  |  |
| `curved/-1/10/9/1` | 1.3674229750 | 1.3674229777 |  | 9,723 | 17 s | 1 | no | $< s_C$ (1.425280) |  |  |
| `curved/-1/10/12/1` | 0.9649253049 | 0.9649253068 |  | 8,845 | 4 s | 2 | no | $< s_C$ (0.968088) |  |  |
| `curved/-1/11/7/1` | 2.7429854975 | 2.7429855030 |  | 11,967 | 61 s | 1 | no | $< s_C$ (2.819697) |  |  |
| `curved/-1/11/8/1` | 1.9892661794 | 1.9892661834 |  | 6,251 | 18 s | 1 | no | $< s_C$ (2.011422) |  |  |
| `curved/-1/11/9/1` | 1.6153760034 | 1.6153760066 |  | 6,085 | 4 s | 1 | no | $< s_C$ (1.627699) |  |  |
| `curved/-1/11/10/1` | 1.3350689623 | 1.3350689650 |  | 12,121 | 4 s | 1 | no | $< s_C$ (1.385961) |  |  |
| `curved/-1/11/12/1` | 0.9912395752 | 0.9912395772 |  | 27,343 | 10 s | 1 | no | $< s_C$ (1.085275) |  |  |
| `curved/-1/12/7/1` | 3.7080603800 | 3.7080603874 |  | 10,785 | 9 s | 1 | no | $< s_C$ (4.062494) |  |  |
| `curved/-1/12/8/1` | 2.1954091743 | 2.1954091787 |  | 1,111,005 | 30 s | 4 | yes | $= s_C$ |  |  |
| `curved/1/3/4/1` | 0.9144203946 | 0.9144203965 | 0.9144203956 | 2,323 | 6 s | 1 | no | $< s_C$ (0.990738) |  |  |
| `curved/1/3/5/1` | 0.7294651172 | 0.7294651186 | 0.7294651180 | 2,177 | 1 s | 1 | no | $< s_C$ (0.754196) |  |  |
| `curved/1/3/6/1` | 0.5609174164 | 0.5609174176 | 0.5609174170 | 673,851 | 5 s | 3 | yes | $= s_C$ | A |  |
| `curved/1/3/7/1` | 0.5051798136 | 0.5051798146 |  | 5,961 | 5 s | 1 | no | $< s_C$ (0.517195) |  |  |
| `curved/1/3/8/1` | 0.4418977694 | 0.4418977703 | 0.4418977699 | 5,705 | 6 s | 1 | no | $< s_C$ (0.448222) |  |  |
| `curved/1/3/10/1` | 0.3507112491 | 0.3507112498 |  | 17,191 | 2 s | 1 | no | $< s_C$ (0.354613) |  |  |
| `curved/1/4/3/1` | 1.6469570037 | 1.6469570070 | 1.6469570054 | 2,251 | 1 s | 1 | no | $< s_C$ (1.712008) |  |  |
| `curved/1/4/5/1` | 0.8832213046 | 0.8832213063 | 0.8832213055 | 6,257 | 10 s | 1 | no | $< s_C$ (0.910099) |  |  |
| `curved/1/4/7/1` | 0.6218932436 | 0.6218932449 |  | 14,373 | 2 s | 1 | no | $< s_C$ (0.629184) |  |  |
| `curved/1/4/8/1` | 0.5249327167 | 0.5249327177 | 0.5249327172 | 351,035 | 14 s | 4 | yes | $= s_C$ | A |  |
| `curved/1/4/9/1` | 0.4786400257 | 0.4786400266 |  | 29,349 | 2 s | 1 | no | $< s_C$ (0.482924) |  |  |
| `curved/1/5/3/1` | 1.8850167762 | 1.8850167800 | 1.8850167782 | 2,019 | 1 s | 1 | no | $< s_C$ (1.902565) |  |  |
| `curved/1/5/4/1` | 1.3421078031 | 1.3421078058 | 1.3421078045 | 4,137 | 6 s | 1 | no | $< s_C$ (1.364325) |  |  |
| `curved/1/5/6/1` | 0.8683090175 | 0.8683090192 | 0.8683090184 | 4,691 | 7 s | 1 | no | $< s_C$ (0.878797) |  |  |
| `curved/1/5/7/1` | 0.7456358769 | 0.7456358783 |  | 8,415 | 7 s | 1 | no | $< s_C$ (0.747639) |  |  |
| `curved/1/5/8/1` | 0.6495761707 | 0.6495761720 | 0.6495761713 | 7,237 | 10 s | 1 | no | $< s_C$ (0.650996) |  |  |
| `curved/1/5/9/1` | 0.5741007243 | 0.5741007255 |  | 8,585 | 2 s | 1 | no | $< s_C$ (0.576722) |  |  |
| `curved/1/5/12/1` | 0.4297264773 | 0.4297264782 |  | 22,271 | 27 s | 1 | no | $< s_C$ (0.430146) |  |  |
| `curved/1/6/4/1` | 1.5259066683 | 1.5259066714 | 1.5259066699 | 311,215 | 4 s | 2 | yes | $= s_C$ |  |  |
| `curved/1/6/5/1` | 1.2126440287 | 1.2126440312 | 1.2126440300 | 10,835 | 2 s | 1 | no | $< s_C$ (1.216526) |  |  |
| `curved/1/6/7/1` | 0.8633692051 | 0.8633692068 |  | 13,163 | 2 s | 1 | no | $< s_C$ (0.865006) |  |  |
| `curved/1/6/8/1` | 0.7556483522 | 0.7556483537 | 0.7556483530 | 348,973 | 6 s | 2 | yes | $= s_C$ |  |  |
| `curved/1/6/9/1` | 0.6707770189 | 0.6707770202 |  | 42,016,985 | 536 s | 3 | yes | $= s_C$ | C |  |

69 cases. Each $s_{\mathrm{lo}}$ is proved by branch-and-bound and each $s_{\mathrm{hi}}$ by the site certifier; where a record exists it lies in $[s_{\mathrm{lo}}, \infty)$, as it must. "boxes" counts the boxes of the final run (the search restarts after an optimiser improvement).
<!-- END TABLE 9.1 -->

<!-- BEGIN ADDITIONAL CASES -->
**Additional cases.** The 14 cases listed here as "to follow" in v1 (`curved/-1/4/10/1`, `curved/-1/6/9/1`, `curved/-1/6/10/1`, `curved/-1/8/10/1`, `curved/-1/8/12/1`, `curved/-1/10/6/1`, `curved/-1/12/9/1`, `curved/-1/12/10/1`, `curved/1/4/10/1`, `curved/1/6/10/1`, `curved/-1/4/6/1`, `curved/1/4/6/1`, `curved/-1/8/6/1`, `curved/-1/3/9/1`) are now proved in Section 9.2 (Table 9.2). The floating-point optimiser finds no fitting pose for `curved/-1/4/3/1`, `curved/-1/7/4/1`, `curved/-1/9/5/1`, `curved/-1/11/6/1`. The site lists `curved/-1/4/3/1` as infeasible. Feasibility of `curved/-1/7/4/1`, `curved/-1/9/5/1`, `curved/-1/11/6/1` is not decided here.
<!-- END ADDITIONAL CASES -->

### 9.2 Concentric optima: a local lemma at the centre

*Motivation (heuristic, not part of any proof).* Let $d = \gcd(N, M) \ge 2$ and suppose the optimum is concentric. At the optimal orientation several pairs (vertex $k$, wall $j$) are active at once: by Lemma 2 these are the pairs with $\alpha_k - \beta_j \equiv \pm\pi/L$. At a side $s_{\mathrm{lo}}$ slightly below $s_C$ every pose is infeasible, but near $\rho = 0$ only by a small margin, while each single function $f_{kj}$ has a first-order term in $(\rho, \theta)$ there. So a box touching $\rho = 0$ is closed by a single pair only if it is very small. [CALC] With the side margin $10^{-9}$, twelve cases used up $4 \cdot 10^8$ boxes without finishing (run of 2026-12-06, `v2/rerun2/`). The fix below averages the pairs that a rotation by $2\pi/d$ permutes. The average has no first-order term in the centre offset, so a whole disc of centres is excluded in closed form. Outside that disc the first-order terms of single pairs are large enough for the branch-and-bound to close boxes quickly.

**Setting.** Let $G = T R(\theta)$ as in Section 7. The centre $c = GO$ is at distance $r$ from $O$ in direction $e = (\cos\varphi, \sin\varphi)$; in the coordinates of Section 9.1, $r = \rho$. Write $c_r = \mathrm{cs}_K(r)$ and $s_r = \mathrm{sn}_K(r)$. The vertices of the piece are $v_k = T w_k$, with $w_k = (\mathrm{cs}_K(R_N), \mathrm{sn}_K(R_N) a_k)$, $a_k = (\cos\alpha_k, \sin\alpha_k)$ and $\alpha_k = \theta + \pi/2 + 2\pi k/N$. The walls of the container with apothem $h$ are $n_j = (-\mathrm{sn}_K(h), \mathrm{cs}_K(h) b_j)$, with $b_j = (\cos\beta_j, \sin\beta_j)$ and $\beta_j = -\pi/2 + 2\pi j/M$. Put

$$
X = \mathrm{cs}_K(h)\mathrm{sn}_K(R_N), \qquad Y = \mathrm{sn}_K(h)\mathrm{cs}_K(R_N), \qquad f_{kj} = n_j \cdot v_k .
$$

For $K > 0$ the conventions of Section 1 put the container, hence the piece and its centre, in the open hemisphere around $O$, so $c_r > 0$, $\mathrm{cs}_K(h) > 0$ and $\mathrm{cs}_K(R_N) > 0$; for $K < 0$ these hold trivially. In particular $X > 0$. If the piece lies in the container, its vertices lie in $C$, so $f_{kj} \le 0$ for all $k, j$ by the definition of $C$ (Section 1).

**Step 1: exact expansion in $r$.** Use the matrix $T$ of Section 7:

$$
f_{kj} = P_{kj} + (c_r - 1)Q_{kj} + s_r S_{kj},
$$
$$
P_{kj} = -Y + X\cos(\alpha_k - \beta_j), \quad Q_{kj} = -Y + X(e\cdot a_k)(e\cdot b_j), \quad S_{kj} = e\cdot\bigl(K\mathrm{sn}_K(h)\mathrm{sn}_K(R_N)a_k + \mathrm{cs}_K(R_N)\mathrm{cs}_K(h)b_j\bigr).
$$

To check this, expand $n_j \cdot T w_k$ using $T w = (c_r w_0 - K s_r (e \cdot w),\ s_r w_0 e + w + (c_r - 1)(e\cdot w)e)$, and write $c_r = 1 + (c_r - 1)$ in the term $c_r n_{j,0} w_0$.

**Step 2: averaging over a class.** Let $\Gamma = \{(iN/d, iM/d) : 0 \le i < d\} \subset \mathbb Z_N \times \mathbb Z_M$, and call the coset $(k, j) + \Gamma$ the *class* of $(k, j)$. On a class:

- $\alpha_k - \beta_j$ takes one value $\delta$ mod $2\pi$;
- $a_k$ and $b_j$ are both rotated by $2\pi i/d$;
- $\alpha_k + \beta_j$ moves by $4\pi i/d$.

The direction $e$ is that of the given pose and stays fixed; only the index pair moves. Let $\bar g$ be the mean of $f_{kj}$ over a class. Since $d \ge 2$, the $d$ rotated vectors sum to zero, so the mean of $S_{kj}$ is $0$. Next,

$$
(e\cdot a_k)(e\cdot b_j) = \tfrac12\cos(\alpha_k - \beta_j) + \tfrac12\cos(2\varphi - \alpha_k - \beta_j).
$$

The mean of the second term is $0$ if $d \ge 3$, because $4\pi/d \not\equiv 0 \pmod{2\pi}$. If $d = 2$ it equals $\tfrac12\cos(2\varphi - \sigma)$, where $\sigma \equiv \alpha_k + \beta_j$ is constant on the class mod $2\pi$. Hence, exactly,

$$
2\bar g = X\cos\delta\,(1 + c_r) + \epsilon_d (c_r - 1) X \cos(2\varphi - \sigma) - 2 c_r Y, \qquad \epsilon_d = [d = 2]. \tag{L1}
$$

**Lemma L.** Let $K \ne 0$, $d = \gcd(N, M) \ge 2$ and $L = \mathrm{lcm}(N, M)$. Suppose a regular $N$-gon with circumradius $R_N$, whose centre is at distance $r$ from $O$, lies in the regular $M$-gon with apothem $h$ (with the conventions of Section 1). Then $E(c_r) \le 0$, where $c_r = \mathrm{cs}_K(r)$ and

$$
E(t) = X\cos(\pi/L)(1 + t) - \epsilon_d X|1 - t| - 2tY .
$$

Equivalently, after dividing by $2c_r\,\mathrm{cs}_K(h)\mathrm{cs}_K(R_N) > 0$ and using $\mathrm{tn}_K(h_C) = \cos(\pi/L)\mathrm{tn}_K(R_N)$:

$$
\mathrm{tn}_K(h) \ge \Lambda_d(r)\,\mathrm{tn}_K(h_C), \qquad \Lambda_d(r) = \frac{1 + c_r}{2c_r} - \epsilon_d\frac{|1 - c_r|}{2c_r\cos(\pi/L)} .
$$

(The side length of the $N$-gon is not used, only its circumradius.)

*Proof.* By Lemma 2 the values of $\alpha_k - \beta_j$ form a coset of $\frac{2\pi}{L}\mathbb Z$, so some pair has $\cos(\alpha_k - \beta_j) \ge \cos(\pi/L)$, and then its whole class has this $\delta$. In (L1) the coefficient $X(1 + c_r)$ of $\cos\delta$ is $\ge 0$ (this is the only place $1 + c_r \ge 0$ is used), and $|\cos(2\varphi - \sigma)| \le 1$. So for this class $2\bar g \ge E(c_r)$. The piece lies in the container, so every $f_{kj} \le 0$, hence $\bar g \le 0$. $\square$

*Remarks.*

1. For $d \ge 3$, $\Lambda_d(r) = (1 + c_r)/(2c_r)$ is the factor $\lambda$ of Section 7, and Lemma L is the quantitative form of that averaging argument. For $K > 0$, $\Lambda_d \ge 1$, so Lemma L gives $h \ge h_C$: a second, shorter proof of Theorem C. In the formal limit $K \to 0$, $c_r \equiv 1$ and $\Lambda_d \equiv 1$, the concentric bound $h \ge h_C$, consistent with the concentric optimality for $\gcd \ge 2$ at $K = 0$ stated in [DM10]. For $K < 0$, $\Lambda_d(r) < 1$ when $r > 0$.
2. For $d = 2$ and $K > 0$, $\Lambda_2(r) < 1$ when $r > 0$ (because $\cos(\pi/L) < 1$), so Lemma L does not prove Conjecture E, and the method of this section cannot reach exact concentric optimality there. This matches Remark 3 of Section 7.
3. [CALC] Lemma L was also checked in floating point against the size needed by each feasible pose among 24,000 random ones ($r \le 0.3$, six $(K, N, M)$ triples). The smallest value of $\mathrm{tn}_K(h)/(\Lambda_d(r)\mathrm{tn}_K(h_C)) - 1$ was $+2.9 \cdot 10^{-4}$ (`v2/selftest.py`).

**Corollary L′ (the disc).** Let $K = \pm 1$. Fix a container of side $s_{\mathrm{lo}}$ (apothem $h$) and a binary64 number $r_0 \in (0, 1)$. If $E(1) > 0$ and $E(\mathrm{cs}_K(r_0)) > 0$, then no piece whose centre is within $r_0$ of $O$ lies in the container, whatever its orientation.

*Proof.* For $0 \le r \le r_0$, $c_r = \mathrm{cs}_K(r)$ lies between $1$ and $\mathrm{cs}_K(r_0)$, because $\mathrm{cs}_K$ is monotone on $[0, r_0]$ (here $K = \pm 1$ and $r_0 < 1 < \pi$). On that interval $|1 - t|$ is $t - 1$ ($K < 0$) or $1 - t$ ($K > 0$), so $E$ is affine there. Its minimum is therefore attained at an endpoint, so $E(c_r) > 0$, which contradicts Lemma L. $\square$

Evaluating $E$ only at the two endpoints, in interval arithmetic, is enough: the true values lie in the computed enclosures, and affinity is a property of the true function.

*Size of the disc* [CALC]. $E(1) = 2(X\cos(\pi/L) - Y) > 0$ says exactly $h < h_C$. Write $\eta = 1 - \mathrm{tn}_K(h)/\mathrm{tn}_K(h_C)$, a margin in $\mathrm{tn}_K$ of the apothem; it is not the side margin $10^{-9}$, and the ratio between the two varies from case to case. Since $c_r = 1 - Kr^2/2 + O(r^4)$,

$$
\Lambda_d(r) = 1 - \kappa\,\frac{r^2}{4} + O(r^4), \qquad \kappa = \begin{cases} 1 & K < 0,\ d \ge 3, \\ 1 + \sec(\pi/L) & K < 0,\ d = 2, \\ \sec(\pi/L) - 1 & K > 0,\ d = 2, \end{cases}
$$

so the largest admissible radius is $r_0 \approx 2\sqrt{\eta/\kappa}$. (For $K > 0$ and $d \ge 3$, $\Lambda_d \ge 1$ and the disc is not needed: that is Theorem C.) In Table 9.2, $\eta$ runs from $4.8 \cdot 10^{-11}$ (`curved/-1/10/6/1`) to $7.4 \cdot 10^{-10}$ (`curved/-1/3/9/1`) at $K = -1$, and from $1.9 \cdot 10^{-9}$ to $1.3 \cdot 10^{-8}$ at $K = 1$. The formula reproduces every $r_0$ of the table to four digits: $9.8 \cdot 10^{-6}$ to $5.5 \cdot 10^{-5}$ at $K = -1$, and $4.7 \cdot 10^{-4}$ to $3.1 \cdot 10^{-3}$ at $K = 1$, where $\kappa = \sec(\pi/L) - 1$ is small.

**Method for the cases of Table 9.2.**

1. *Candidate and upper bound.* As in Section 9.1. The pose found by the optimiser, as exact binary64 numbers $(x, y, \theta)$ (here $|x|, |y| < 2 \cdot 10^{-16}$; the argument does not use that the pose is concentric), is certified with `certify.transform` to lie strictly inside the container of side $s_{\mathrm{hi}} = s_{\mathrm{opt}}(1 + 10^{-9})$. Here $s_{\mathrm{lo}} = s_{\mathrm{opt}}(1 - 10^{-9})$, and [CALC] $s_{\mathrm{opt}}$ agrees with the closed form $s_C$ to about $10^{-15}$.
2. *Disc.* $r_0$ is the largest binary64 number, found by bisection, for which $E(1) > 0$ and $E(\mathrm{cs}_K(r_0)) > 0$ hold in 256-bit interval arithmetic. The constants are $\mathrm{sn}_K(h)$ and $\mathrm{cs}_K(h)$ of the container of side $s_{\mathrm{lo}}$, $\mathrm{cs}_K(R_N)$ and $\mathrm{sn}_K(R_N)$ from `certify.Geometry`, and $\cos(\pi/L)$ and $\mathrm{cs}_K(r_0)$ from the series of `rigorous.py`. Corollary L′ then excludes $\rho \le r_0$. The bisection only proposes $r_0$; the checker re-verifies it as a fixed binary64 input.
3. *The rest.* This is the branch-and-bound of Section 9.1, with the same test, enclosures, arithmetic and bisection rule, on the root box $[r_0, \rho_{\max}] \times [0, \pi/M] \times [0, 2\pi/N]$. The symmetry reductions of Section 9.1 preserve $\rho$, so they map the region $\rho \ge r_0$ into itself, and Corollary L′ covers every direction and orientation at $\rho \le r_0$. The closed disc and the box overlap on $\rho = r_0$, so the two parts together cover every pose.

**Checker.** `v2/p1v2_check.py` replays a certificate without importing the search code (`p1_search.py`, `fiv.py`, `v2/p1v2_search.py`, `v2/local_lemma.py`). It:

- checks that $N, M$ are integers $\ge 3$, $\gcd(N, M) \ge 2$ and $K = \pm 1$;
- re-evaluates $E(1)$, $E(\mathrm{cs}_K(r_0))$ and, for $K > 0$, $\mathrm{cs}_K(r_0) > 0$ at 256 bits. It computes $\mathrm{sn}_K(h)$ from $\mathrm{tn}_K(s_{\mathrm{lo}}/2) = \mathrm{sn}_K(h)\tan(\pi/M)$; this is the formula `certify.Geometry.container` also uses, evaluated in a separate code path;
- checks that the root box has lower corner exactly $(r_0, 0, 0)$, and its upper corner as in Section 9.1;
- re-certifies the upper pose at $s_{\mathrm{hi}}$, checks $s_{\mathrm{lo}} < s_{\mathrm{hi}}$ and $s_{\mathrm{hi}}/s_{\mathrm{lo}} - 1 < 2.1 \cdot 10^{-9}$ exactly, and checks $s_C < s_{\mathrm{hi}}$ by showing $E(1) < 0$ for the container of side $s_{\mathrm{hi}}$ (256-bit intervals);
- replays the tree, checks that every leaf's pair index lies in $[0, NM)$, and closes every leaf with `p1_check.closes` (80-bit mpmath, forward-mode AD mean-value form), as in Section 9.1.

Every check raises an exception on failure. An exception of any kind while checking a certificate marks that certificate FAILED, and the remaining certificates are still checked. `v2/selftest.py` confirms that the checker rejects each of the following:

- $r_0$ enlarged by a factor 1.5 (rejected by Lemma L);
- the header $r_0$ halved, which leaves a gap below the root box;
- $s_{\mathrm{lo}}$ replaced by $s_{\mathrm{hi}} > s_C$ (rejected because $E(1) \le 0$);
- one leaf dropped;
- a wrong pair on a leaf, and a pair index equal to $NM$;
- a case relabelled with $\gcd = 1$, with $N < 0$, or with $M = 0$ (disk container, not covered by Lemma L);
- $s_{\mathrm{hi}}$ below $s_{\mathrm{lo}}$, and $s_{\mathrm{hi}}$ between $s_{\mathrm{lo}}$ and $s_C$.

The trusted base is that of Section 9.1: correctly rounded binary64 $+, -, \times$ (search only); mpmath's outward-rounded interval $+, -, \times, /, \sqrt{\ }$ and integer powers; and the series of `rigorous.py` and `certify.Geometry`.

**Proposition D′ (computer-assisted).** For each case of Table 9.2, no piece fits in the regular $M$-gon of side $s_{\mathrm{lo}}$, and the certified pose fits in the one of side $s_{\mathrm{hi}}$, with $s_{\mathrm{hi}}/s_{\mathrm{lo}} - 1 < 2.1 \cdot 10^{-9}$. Moreover $s_{\mathrm{lo}} < s_C < s_{\mathrm{hi}}$ (the checker verifies $E(1) > 0$ at $s_{\mathrm{lo}}$ and $E(1) < 0$ at $s_{\mathrm{hi}}$). Since $h_C$ is below the apothem of the container of side $s_{\mathrm{hi}}$, which exists, the concentric container of Proposition C₀ exists, and $s^* \le s_C$. Hence

$$
s_{\mathrm{lo}} \le s^* \le s_C, \qquad 1 - s_{\mathrm{lo}}/s_C < 2.1 \cdot 10^{-9}\ \text{(proved)}, \qquad 1 - s_{\mathrm{lo}}/s_C \approx 1.0 \cdot 10^{-9}\ \text{[CALC]}.
$$

So the concentric value $s_C$ is optimal to within about $10^{-9}$ relative. Exact optimality of $s_C$ is not claimed: an off-centre pose with side in $[s_{\mathrm{lo}}, s_C)$ is not excluded.

**Table 9.2.** Cases proved by Lemma L and branch-and-bound. Columns:

- $s_{\mathrm{lo}}$, $s_{\mathrm{hi}}$: rounded outward to 10 decimals ($s_{\mathrm{lo}}$ down, $s_{\mathrm{hi}}$ up). The exact values are the binary64 numbers in the certificates.
- $s_C$: the closed form of Proposition C₀ (13 digits, display only).
- $r_0$: radius of the disc excluded by Corollary L′.
- boxes: boxes in the branch-and-bound on $\rho \ge r_0$.
- v1 boxes: the 2026-12-06 run of `p1_search.py` on the full box at the same $s_{\mathrm{lo}}$. "budget" means it stopped unproved at $4 \cdot 10^8$ boxes.
- search, check: wall time on one shared core at `nice -n 19` (check: from `v2/check.log`).
- thm: already settled by a theorem of this page (a cross-check).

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

All 14 certificates are replayed by `v2/p1v2_check.py`. Status of the rows:

- `curved/-1/6/9/1`, `-1/8/12/1` and `-1/12/9/1` ($K < 0$, $\gcd \ge 3$) are not covered by Theorem C. For them $s_{\mathrm{lo}} \le s^* \le s_C$ is a computer-assisted result: the concentric value is optimal to within about $10^{-9}$.
- The seven $\gcd = 2$ rows at $K = -1$ (`-1/4/6`, `-1/4/10`, `-1/6/10`, `-1/8/6`, `-1/8/10`, `-1/10/6`, `-1/12/10`) are also new, with the same conclusion. For $K < 0$, $\gcd = 2$ concentric optimality is not general: `curved/-1/10/12/1` is off-centre (Section 8).
- The three $K = 1$ rows are rigorous evidence for Conjecture E: $s^*$ is within about $10^{-9}$ of $s_C$, but not proved equal to it (Remark 2).
- `curved/-1/3/9/1` is Theorem A ($3 \mid 9$) and serves as a cross-check.

[CALC] The method does not depend on $10^{-9}$. At $10^{-11}$ and $10^{-12}$, the hardest case, `curved/-1/10/6/1`, needs $1.4 \cdot 10^6$ and $3.2 \cdot 10^6$ boxes ($r_0 = 9.8 \cdot 10^{-7}$ and $3.1 \cdot 10^{-7}$). Without certificates these are not claimed.

[CALC] Before the proofs, a multistart search was run for each of the 12 cases that failed on 2026-12-06: 3,000 Nelder–Mead runs, half started anywhere in the reduced pose box and half with $\rho < 0.05$. In every case the best pose was concentric ($\rho < 10^{-15}$, side equal to $s_C$ to $3 \cdot 10^{-15}$). The best local optimum with $\rho > 10^{-3}$ was $0.2\%$ to $4.3\%$ above $s_C$ for $\gcd = 2$. None was found for $\gcd \ge 3$ or for `curved/1/4/6/1`. (`v2/multistart.py`, `v2/multistart.jsonl`; not part of any proof. Table 9.2 does not rely on it, because the lower bound is proved directly.)

## 10. Site problems settled

`theorem_ids.py` classifies all 9900 problems `curved/K/N/M/1` and writes `theorem_cases.csv` (columns `id, K, N, M, category, optimal_s`). Every real-number decision it makes (existence of the unit piece, existence of a container) is taken with the site's interval library, and it stops on an undecided inequality; none occurred. The values in `optimal_s` are the closed forms evaluated at 30 digits and written with 17 significant digits.

The two new families, as $(N, M)$ pairs with the curvatures at which the unit piece exists:

<!-- BEGIN ID LISTS -->
*Theorem A ($N \mid M$, $N \ne M$): 69 problems.*

| $(N, M)$ | curvatures $K$ |
|---|---|
| (3, 6) | -6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194, -1, -1e-06, 1e-06, 1, 1.225778283313099 |
| (3, 9) | -6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194, -1, -1e-06, 1e-06, 1, 1.225778283313099 |
| (3, 12) | -6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194, -1, -1e-06, 1e-06, 1, 1.225778283313099 |
| (4, 8) | -6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194, -1, -1e-06, 1e-06, 1, 1.225778283313099 |
| (4, 12) | -6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194, -1, -1e-06, 1e-06, 1, 1.225778283313099 |
| (5, 10) | -6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194, -1, -1e-06, 1e-06, 1, 1.225778283313099 |
| (6, 12) | -6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194, -1, -1e-06, 1e-06, 1 |

*Theorem C ($K > 0$, $\gcd \ge 3$, no divisibility): 98 problems.*

| $(N, M)$ | curvatures $K$ |
|---|---|
| (6, 9) | 1e-06, 1 |
| (8, 12) | 1e-06 |
| (9, 6) | 1e-06 |
| (9, 12) | 1e-06 |
| (12, 8) | 1e-06 |
| (12, 9) | 1e-06 |
| (15, 6) | 1e-06 |
| (15, 9) | 1e-06 |
| (15, 10) | 1e-06 |
| (15, 12) | 1e-06 |
| (16, 12) | 1e-06 |
| (18, 12) | 1e-06 |
| (20, 8) | 1e-06 |
| (20, 12) | 1e-06 |
| (21, 6) | 1e-06 |
| (21, 9) | 1e-06 |
| (21, 12) | 1e-06 |
| (24, 9) | 1e-06 |
| (25, 10) | 1e-06 |
| (27, 6) | 1e-06 |
| (27, 12) | 1e-06 |
| (28, 8) | 1e-06 |
| (28, 12) | 1e-06 |
| (30, 9) | 1e-06 |
| (30, 12) | 1e-06 |
| (32, 12) | 1e-06 |
| (33, 6) | 1e-06 |
| (33, 9) | 1e-06 |
| (33, 12) | 1e-06 |
| (35, 10) | 1e-06 |
| (36, 8) | 1e-06 |
| (39, 6) | 1e-06 |
| (39, 9) | 1e-06 |
| (39, 12) | 1e-06 |
| (40, 12) | 1e-06 |
| (42, 9) | 1e-06 |
| (42, 12) | 1e-06 |
| (44, 8) | 1e-06 |
| (44, 12) | 1e-06 |
| (45, 6) | 1e-06 |
| (45, 10) | 1e-06 |
| (45, 12) | 1e-06 |
| (48, 9) | 1e-06 |
| (51, 6) | 1e-06 |
| (51, 9) | 1e-06 |
| (51, 12) | 1e-06 |
| (52, 8) | 1e-06 |
| (52, 12) | 1e-06 |
| (54, 12) | 1e-06 |
| (55, 10) | 1e-06 |
| (56, 12) | 1e-06 |
| (57, 6) | 1e-06 |
| (57, 9) | 1e-06 |
| (57, 12) | 1e-06 |
| (60, 8) | 1e-06 |
| (60, 9) | 1e-06 |
| (63, 6) | 1e-06 |
| (63, 12) | 1e-06 |
| (64, 12) | 1e-06 |
| (65, 10) | 1e-06 |
| (66, 9) | 1e-06 |
| (66, 12) | 1e-06 |
| (68, 8) | 1e-06 |
| (68, 12) | 1e-06 |
| (69, 6) | 1e-06 |
| (69, 9) | 1e-06 |
| (69, 12) | 1e-06 |
| (75, 6) | 1e-06 |
| (75, 9) | 1e-06 |
| (75, 10) | 1e-06 |
| (75, 12) | 1e-06 |
| (76, 8) | 1e-06 |
| (76, 12) | 1e-06 |
| (78, 9) | 1e-06 |
| (78, 12) | 1e-06 |
| (80, 12) | 1e-06 |
| (81, 6) | 1e-06 |
| (81, 12) | 1e-06 |
| (84, 8) | 1e-06 |
| (84, 9) | 1e-06 |
| (85, 10) | 1e-06 |
| (87, 6) | 1e-06 |
| (87, 9) | 1e-06 |
| (87, 12) | 1e-06 |
| (88, 12) | 1e-06 |
| (90, 12) | 1e-06 |
| (92, 8) | 1e-06 |
| (92, 12) | 1e-06 |
| (93, 6) | 1e-06 |
| (93, 9) | 1e-06 |
| (93, 12) | 1e-06 |
| (95, 10) | 1e-06 |
| (96, 9) | 1e-06 |
| (99, 6) | 1e-06 |
| (99, 12) | 1e-06 |
| (100, 8) | 1e-06 |
| (100, 12) | 1e-06 |
<!-- END ID LISTS -->

Cross-check [CALC]: the 23 site records in the categories `lemmaB`, `thmA_disk` and `thmA` all lie above the closed-form value, by $7 \cdot 10^{-12}$ to $9.1 \cdot 10^{-11}$ relative (the margin of the site's certified re-solve). None lies below.

## 11. Remarks outside the proofs

- [CALC] Concentric optima are degenerate for a branch-and-bound that tests one constraint at a time. Several constraints are active at once, and the search for $\gcd \ge 2$ cases takes far more boxes than for coprime cases of similar size; in v1 this left 14 cases "to follow". Lemma L removes the degenerate neighbourhood (Section 9.2); the remaining region needs $5 \cdot 10^2$ to $1.3 \cdot 10^5$ boxes instead of more than $4 \cdot 10^8$.
- For the four certified cases neither bound depends on `p1_search.py`: `p1_check.py` replays the lower bound leaf by leaf and re-certifies the upper pose. For the other cases of Table 9.1 the lower bound rests on `p1_search.py` and `fiv.py`, and the upper bound on the site's certifier as called by `p1_search.py`. For the cases of Table 9.2 the disc, the leaves, the upper pose and $s_C < s_{\mathrm{hi}}$ are all re-verified by `v2/p1v2_check.py`.

## 12. References

- [DM10] S. J. Dilworth and S. R. Mane, *On a problem of Croft on optimally nested regular polygons*, Journal of Geometry 99 (2010), 43–66. doi:10.1007/s00022-011-0065-3. Read: the abstract (the answer depends on $\gcd(m, n)$; concentric optima if and only if $\gcd > 1$; complete solution for the non-coprime case; partial results and a conjecture for the coprime case). Their proofs were not used here.
- [Fi15] M. Firsching, *Computing maximal copies of polytopes contained in a polytope*, Experimental Mathematics 24 (2015); arXiv:1407.0683. Read: the abstract and the statement that the Dilworth–Mane conjecture was checked to about $10^{-10}$ for $m, n \le 120$.
- PolyPack, `docs/spaces/CURVED.md` (model, chart argument, unit pieces, container conventions) and `python/curved/rigorous.py`, `python/curved/certify.py` (interval library and certifier used for the constants and upper bounds).

## 13. How to check

Requirements: Python 3 with `mpmath`, `numpy` and `scipy`, and the site's `python/curved` directory. The scripts find it as `../curved` (when placed in `python/proofs/`) or through the environment variable `POLYPACK_CURVED`.

```sh
python3 fiv.py                                  # interval series self-check
python3 theorem_ids.py --records data/curved/records.json   # Section 10: categories, CSV, record cross-check
python3 p1_check.py certs/cert_3_4_m1.gz certs/cert_3_5_m1.gz certs/cert_3_6_m1.gz certs/cert_3_8_m1.gz
python3 p1_search.py 3 6 -1 --cert /tmp/c.gz    # re-run one case of Table 9.1 (any N M K from cases.txt)
sh run_case.sh N M K                            # the same, writing rerun/N_M_K.json
python3 make_tables.py                          # rebuilds Table 9.1 and the id lists of this page
```

Section 9.2 (v2). The scripts are in `v2/` and import `../p1_check.py` and `../p1_search.py`; they need the same `POLYPACK_CURVED` setup. Run them from `v2/` (the paths in `certs/SHA256SUMS` are relative to it):

```sh
cd v2
shasum -a 256 -c certs/SHA256SUMS               # certificate integrity
python3 p1v2_check.py certs/*.gz                # Table 9.2: replays all 14 certificates (output as in check.log)
python3 selftest.py                             # tampered certificates are rejected; Lemma L float check
sh run_all.sh                                   # re-runs the 14 searches and rewrites results/ and certs/ (PYTHON=python3 by default)
python3 make_results.py                         # rebuilds Table 9.2 (results.md) from results/, rerun2/ and check.log
```

`make_tables.py` is the v1 script: it rewrites the "Additional cases" paragraph of Section 9.1 to its v1 wording, which lists the 14 cases of Table 9.2 as "to follow".

`p1_check.py` and `v2/p1v2_check.py` print one line per certificate and raise an error on any gap. The machine checks repeat the computations described in Sections 9 and 10; the proofs of Theorems A and C and Lemma B do not depend on them.

## 14. Changelog

- **v2 (2026-12-06).** Section 9.2 (new), revised after two independent AI reviews (mathematics and code):
  - Lemma L: a closed-form local bound at the concentric pose for $\gcd(N, M) \ge 2$. Averaging the constraints of one pose over the orbits of the rotation by $2\pi/d$ removes every first-order term in the centre offset $r$ and gives $\mathrm{tn}_K(h) \ge \Lambda_d(r)\mathrm{tn}_K(h_C)$; for $d \ge 3$ this is the averaging of Section 7 made quantitative, and for $K > 0$ it re-proves Theorem C. Corollary L′ excludes a disc $\rho \le r_0$ ($r_0 \approx 10^{-5}$ to $3 \cdot 10^{-3}$).
  - Proposition D′ and Table 9.2: the 14 cases listed as "to follow" in v1 are proved, $s_{\mathrm{lo}} \le s^* \le s_C < s_{\mathrm{hi}}$ with $s_{\mathrm{hi}}/s_{\mathrm{lo}} - 1 < 2.1 \cdot 10^{-9}$: the concentric value is optimal to within about $10^{-9}$, not exactly. Twelve had stopped unproved at $4 \cdot 10^8$ boxes; now each needs at most $1.3 \cdot 10^5$ boxes and 5 s of search. New $K < 0$, $\gcd \ge 3$ results outside Theorem C: `curved/-1/6/9/1`, `-1/8/12/1`, `-1/12/9/1`. The three $K = 1$ cases are added to the evidence for Conjecture E (Section 8). The four cases whose feasibility is undecided are unchanged.
  - New checker `v2/p1v2_check.py`: re-verifies the disc inequality independently of the search code, replays the leaves, re-certifies the upper pose, and checks $s_C < s_{\mathrm{hi}}$ in interval arithmetic; it validates $N, M$ and the pair indices and reports any exception as a failed certificate. `v2/selftest.py` tampers with a certificate in eleven ways and checks that each is rejected.
  - Changes from review: the draft's claim of exact concentric optimality was reduced to $s_{\mathrm{lo}} \le s^* \le s_C$ (with $s^* \le s_C$ from Proposition C₀ alone, not from the certified pose, which is concentric only up to rounding); displayed bounds are rounded outward; the count of $\gcd = 2$, $K = -1$ rows (seven), the explanation of $r_0$ (a margin in $\mathrm{tn}_K$ of the apothem, with the $K > 0$, $d = 2$ formula), the hypotheses of Lemma L, the notation ($c_r$ for $\mathrm{cs}_K(r)$, $r = \rho$), the trusted base (integer powers) and the check times (from `v2/check.log`) were corrected.
- **v1 (2026-12-05).** First version, revised after two independent AI reviews:
  - Conjecture E (concentric optimality for every $K$ and $\gcd \ge 2$) was false: `curved/-1/10/12/1` has a proven off-centre optimum below $s_C$. Restricted to $K > 0$, $\gcd = 2$; Section 8 rewritten.
  - The 1744 unsettled problems were called "feasible"; Lemma B only fails to exclude them. Relabelled "not settled".
  - The claim that every coprime optimum is off-centre is now limited to computed cases and labelled [CALC].
  - The certificate now carries $s_{\mathrm{hi}}$ and the pose, and `p1_check.py` re-certifies the upper bound and checks the bracket width; the four headline cases were re-run and re-checked.
  - Prop. D's lower bound is stated as $s_{\mathrm{lo}} \le s^*$ (the strict version needed a compactness argument); the unproved sentence "the infimum is a minimum" was removed.
  - Disk-in-disk ($N = M = 0$) is now proved explicitly; the existence of the unit piece for $K > 0$ is a standing assumption.
  - Corrections in Section 3 ($q^*$ is $K$ times the dual form; the model's metric; $\langle y, y\rangle > 0$ and $\|y\|$ defined) and in Remark 3 of Section 7 (direction of the stretch).
  - Checks raise exceptions instead of `assert`; the record cross-check tolerance is $10^{-15}$; the shared trusted base of search and checker is stated; Table 9.1 marks cases already settled by Theorems A or C.

Not yet reviewed by a human mathematician.
