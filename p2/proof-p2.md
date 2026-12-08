# Two regular polygons in a regular polygon of constant curvature

**Version 2, 2026-12-08** (version 1: 2026-12-06).

**Abstract.** For the site's constant-curvature problems `curved/K/N/M/2` (two regular $N$-gons of side 1 with disjoint interiors inside the smallest regular $M$-gon or disk centred at the base point) with $N$ odd, we prove:

- **Theorem 1.** If $h_N < \pi/(2\sqrt K)$ when $K > 0$, every container that holds two pieces has circumradius (for a disk, radius) at least $h_N = R_N + \rho_N$, the distance from a vertex of the piece to the opposite side. The proof is three lines once one notices that the base point lies outside the interior of one of the two pieces (Lemma W). The bound holds for every number of pieces $P \ge 2$.
- **Theorem 2.** For two pieces the bound is attained by two pieces glued along a side whose midpoint is the base point, with their far vertices on the container's boundary: always in a disk container, and in a regular $M$-gon exactly when $M$ is even and the glued pair, far vertices at opposite corners, fits. Otherwise (every odd $M$, and even $M$ when the glued pair does not fit) the optimum is strictly larger. For triangles ($N = 3$) the glued pair fits for every site curvature when $M = 4, 8, 12$ (by hand), and when $M = 6, 10$ except for `curved/-6.519717439579256/3/6/2`.

Together with a computer-assisted classification (Proposition 4: which site problems meet the hypothesis of Theorem 2(b), decided in 256-bit interval arithmetic), they give the exact optimum of 474 site problems (394 disk containers, 80 polygon containers; every id is in `p2_cases.csv`). The ten site records among them lie between $4 \cdot 10^{-11}$ and $10^{-10}$ (relative) above the exact values. For the eight triangle cases **`curved/±1/3/M/2` with $M \in \{3, 5, 7, 9\}$** a rigorous interval branch-and-bound proves $s_{\mathrm{lo}} \le s^* \le s_{\mathrm{hi}}$, i.e. it determines $s^*$ within a relative $s_{\mathrm{hi}}/s_{\mathrm{lo}} - 1$ of $1.001 \cdot 10^{-9}$ (`curved/-1/3/3/2`, `-1/3/5/2`, `-1/3/7/2`, `-1/3/9/2`) or $1.001 \cdot 10^{-4}$ (`curved/1/3/3/2`, `1/3/5/2`, `1/3/7/2`, `1/3/9/2`) (Proposition 3, Table 6.1), with certificates and an independent checker. For $M = 7, 9$ the site had no record as of 2026-12-08; the upper bounds are configurations we computed, certified with the site's certifier and posted as the site's first records. All other odd-$M$ cases remain open (Section 6).

**Status.** Lemma W and Theorems 1 and 2 are proved by hand in this document. Proposition 4 is decided by a short interval-arithmetic script (`closed_form.py`, 256-bit intervals from the site's library); its triangle cases with $4 \mid M$ are also proved by hand (Theorem 2(b)). Proposition 3 is computer-assisted: the proof is the replay of the certificates by `p2_check.py`, which trusts correctly rounded IEEE binary64 $+, -, \times$, `float.fromhex`, the conversion of an exact rational to the nearest binary64 number, `numpy.nextafter`, and the site's interval library and certifier. Not reviewed by a human mathematician.

**Credit.** Prepared by joegun.

## Contents

1. [Conventions](#1-conventions)
2. [Results](#2-results)
3. [Facts about the model](#3-facts-about-the-model)
4. [Lemma W and the proof of Theorem 1](#4-lemma-w-and-the-proof-of-theorem-1)
5. [Proof of Theorem 2](#5-proof-of-theorem-2)
6. [Computer-assisted cases (odd M)](#6-computer-assisted-cases-odd-m)
7. [Site problems settled](#7-site-problems-settled)
8. [Remarks and open cases](#8-remarks-and-open-cases)
9. [References](#9-references)
10. [How to check](#10-how-to-check)
11. [Changelog](#11-changelog)

## 1. Conventions

We use the site's conventions (`docs/spaces/CURVED.md`) and the notation of the one-piece page [P1].

**Space.** $S_K$ is the site's surface of constant curvature $K \ne 0$ (the hyperbolic plane for $K < 0$, an open hemisphere for $K > 0$); the site uses ten values, $K \in \{-6.519717439579256, -4.50521902808615, -3.4413111779836725, -2.3365290558829845, -1.1892985685754194, -1, -10^{-6}, 10^{-6}, 1, 1.225778283313099\}$. The model is

$$
S_K = \{ v \in \mathbb R^3 : \langle v, v\rangle = 1,\ v_0 > 0\}, \qquad \langle v, w\rangle = v_0 w_0 + K(v_1 w_1 + v_2 w_2),
$$

with base point $O = (1, 0, 0)$; for $K > 0$ this is the open hemisphere around $O$, and every admissible container lies in it. Isometries are the linear maps preserving $\langle\cdot,\cdot\rangle$ on $\hat S_K = \{\langle v, v\rangle = 1\}$ (the whole sphere for $K > 0$, the sheet $v_0 > 0$ for $K < 0$); for $K > 0$ we apply them in $\hat S_K$, where $\langle v, w\rangle = \mathrm{cs}_K(d(v, w))$ still holds, and only the final configurations need to lie in $S_K$. We write $\mathrm{cs}_K(x) = \cos(\sqrt K x)$, $\mathrm{sn}_K(x) = \sin(\sqrt K x)/\sqrt K$ for $K > 0$, $\mathrm{cs}_K(x) = \cosh(\sqrt{-K} x)$, $\mathrm{sn}_K(x) = \sinh(\sqrt{-K}x)/\sqrt{-K}$ for $K < 0$, and $\mathrm{tn}_K = \mathrm{sn}_K/\mathrm{cs}_K$; $\mathrm{cs}_K^2 + K\mathrm{sn}_K^2 = 1$. The point at distance $x$ from $O$ in direction $u$ ($|u| = 1$) is $\mathrm{cs}_K(x)O + \mathrm{sn}_K(x)(0, u)$.

**Pieces.** A piece is a closed regular $N$-gon with geodesic side 1. Its circumradius $R_N$ and inradius $\rho_N$ satisfy $\mathrm{sn}_K(1/2) = \mathrm{sn}_K(R_N)\sin(\pi/N)$ and $\mathrm{tn}_K(1/2) = \mathrm{sn}_K(\rho_N)\tan(\pi/N)$. For $K > 0$ it exists if and only if $\sqrt K < 2\pi/N$, and then $R_N < \pi/(2\sqrt K)$. The standard piece $P_0$ is centred at $O$ with vertex $k$ at $u_k = \mathrm{cs}_K(R_N)O + \mathrm{sn}_K(R_N)(0, e(\pi/2 + 2\pi k/N))$, $e(t) = (\cos t, \sin t)$; every piece is $GP_0$ for an orientation-preserving isometry $G$. A piece is geodesically convex: the chart image of $P_0$ is a Euclidean regular $N$-gon, chart convexity is geodesic convexity (Section 3(b)), and isometries map geodesics to geodesics. For $N$ odd put

$$
h_N = R_N + \rho_N .
$$

For triangles $h_3 = a$, the altitude, with $\mathrm{cs}_K(a) = \mathrm{cs}_K(1)/\mathrm{cs}_K(1/2)$ (Section 3(e)).

**Container.** A closed regular $M$-gon ($M \ge 3$) centred at $O$ with walls of outward normal direction $\beta_j = -\pi/2 + 2\pi j/M$ at distance $h$ (apothem) from $O$, side $s$ and circumradius $R_c$; wall $j$ is the line $n_j\cdot v = 0$ with $n_j = (-\mathrm{sn}_K(h), \mathrm{cs}_K(h)\cos\beta_j, \mathrm{cs}_K(h)\sin\beta_j)$, and $C = \{v \in S_K : n_j\cdot v \le 0 \text{ for all } j\}$ ($\cdot$ is the Euclidean dot product). The corner between walls $j$ and $j + 1$ is at distance $R_c$ from $O$ in direction $-\pi/2 + \pi/M + 2\pi j/M$. Or ($M = 0$) the closed disk of radius $r$ about $O$, scored by its diameter $2r$. For $K > 0$ the container must lie in the open hemisphere: $s < 2\pi/(M\sqrt K)$, $r < \pi/(2\sqrt K)$.

**The problem.** $s^*(K, N, M, P)$ is the infimum of the sizes ($s$, or $2r$) of containers that contain $P$ pieces with pairwise disjoint interiors. As in [P1], $\mathrm{side}_R(R_c)$ is the side of the regular $M$-gon with circumradius $R_c$: $\mathrm{sn}_K(\mathrm{side}_R(R_c)/2) = \mathrm{sn}_K(R_c)\sin(\pi/M)$.

**Labels.** Remarks labelled [CALC] rest on a computation and are outside the proofs. Propositions 3 and 4 are computer-assisted statements; Sections 6 and 7 say exactly what the computer checks.

## 2. Results

**Lemma W (an outside point is far from some vertex).** Let $N \ge 3$ be odd, $T$ a unit regular $N$-gon and $X$ a point not in the interior of $T$; for $K > 0$ assume $T$ and $X$ lie in the open hemisphere around $O$ and $h_N < \pi/(2\sqrt K)$. Then some side $e$ of $T$ has $X$ on the closed side of its line away from $T$, and the vertex $u$ of $T$ opposite $e$ satisfies $d(X, u) \ge h_N$.

**Theorem 1 (lower bound).** Let $N \ge 3$ be odd and $P \ge 2$; for $K > 0$ assume $h_N < \pi/(2\sqrt K)$. If a regular $M$-gon ($M \ge 3$) or disk ($M = 0$) centred at $O$ contains $P$ unit regular $N$-gons with pairwise disjoint interiors, its circumradius (radius) is at least $h_N$. Hence

$$
s^*(K, N, M, P) \ge \mathrm{side}_R(h_N) \quad (M \ge 3), \qquad s^*(K, N, 0, P) \ge 2h_N .
$$

**Theorem 2 (when the bound is attained, for two pieces).** Let $N \ge 3$ be odd and, for $K > 0$, $h_N < \pi/(2\sqrt K)$.

- (a) $s^*(K, N, 0, 2) = 2h_N$.
- (b) Let $M \ge 4$ be even, let $C$ be the regular $M$-gon with circumradius $h_N$, and let $Q$ be the *glued pair*: the piece $T_1$ centred at distance $\rho_N$ from $O$ in a corner direction $\gamma$ with a vertex pointing along $\gamma$, and its image $T_2$ under the rotation by $\pi$ about $O$. If every vertex of $Q$ lies in $C$, then $s^*(K, N, M, 2) = \mathrm{side}_R(h_N)$. For $N = 3$ the hypothesis holds whenever $4 \mid M$, and for $M \equiv 2 \pmod 4$ exactly when the apothem of $C$ is at least $1/2$.
- (c) Let $M \ge 3$. If $M$ is odd, or $M$ is even and some vertex of the glued pair $Q$ of (b) lies strictly outside $C$, then $s^*(K, N, M, 2) > \mathrm{side}_R(h_N)$.

**Proposition 4 (computer-assisted classification).** Among the site problems `curved/K/N/M/2` with $N$ odd, $M \in \{4, 6, 8, 10, 12\}$, the unit $N$-gon existing, and $h_N < \pi/(2\sqrt K)$ if $K > 0$ (1970 problems), say the glued pair *fits strictly* when every vertex other than the two far vertices lies strictly inside every wall and each far vertex lies strictly inside every wall not through it. It fits strictly in exactly the 80 problems listed in `p2_cases.csv` as `exact_poly`, and in each of the other 1890 some vertex of it lies strictly outside a wall. The 80 include $N = 3$ with every $M \in \{4, 6, 8, 10, 12\}$ at every site $K$ except `curved/-6.519717439579256/3/6/2`. Every inequality is decided by `closed_form.py` in 256-bit interval arithmetic (Section 7). So Theorem 2(b) gives the exact optimum in the 80 problems, and Theorem 2(c) a strict lower bound in the other 1890.

**Proposition 3 (computer-assisted, odd $M$).** For each case of Table 6.1, no two unit triangles with disjoint interiors lie in the regular $M$-gon of side $s_{\mathrm{lo}}$, and two such triangles lie in the one of side $s_{\mathrm{hi}}$ (the site's certified record, or for $M = 7, 9$ our configuration in `upper/`, certified by the site's certifier). Hence $s_{\mathrm{lo}} \le s^* \le s_{\mathrm{hi}}$, with the relative gap stated in the table.

## 3. Facts about the model

Facts (a)–(d) are proved in [P1, Section 3]; we restate them.

**(a) Distance.** $\langle v, w\rangle = \mathrm{cs}_K(d(v, w))$ for $v, w \in S_K$. In particular $v_0 = \mathrm{cs}_K(d(O, v))$, which increases with $d(O, v)$ for $K < 0$ and decreases for $K > 0$ (distances below $\pi/\sqrt K$).

**(b) The chart.** $p(v) = (v_1, v_2)/v_0$ (Beltrami–Klein for $K < 0$, gnomonic for $K > 0$) is a homeomorphism of $S_K$ onto an open disk (for $K < 0$) or onto $\mathbb R^2$ (for $K > 0$) that maps geodesics to straight segments. So a geodesic convex polygon is mapped to the Euclidean convex polygon with the image corners, interiors correspond, and for a covector $n \ne 0$ the set $\{v \in S_K : n\cdot v = 0\}$ is empty or a line whose two open sides are $\{n\cdot v > 0\}$ and $\{n\cdot v < 0\}$ ($n\cdot v = v_0(n_0 + n_1p_1 + n_2p_2)$ with $v_0 > 0$). The line through two points $V \ne W$ is $\{(W \times V)\cdot v = 0\}$ ($\times$ the Euclidean cross product), since $W \times V$ vanishes on $V$ and $W$. For two points of $S_K$ (in the open hemisphere if $K > 0$), the geodesic segment joining them is the preimage of the chart segment and realises their distance.

**(c) Regular polygons.** For a regular $M$-gon centred at $O$: $\mathrm{sn}_K(s/2) = \mathrm{sn}_K(R_c)\sin(\pi/M)$, $\mathrm{tn}_K(s/2) = \mathrm{sn}_K(h)\tan(\pi/M)$, $\mathrm{tn}_K(h) = \mathrm{tn}_K(R_c)\cos(\pi/M)$; $s$, $h$ and $R_c$ increase together, and containers with the same orientation are nested. So the size is an increasing function of $R_c$, and $s^* \ge \mathrm{side}_R(R_0)$ follows once every container holding the pieces has $R_c \ge R_0$.

**(d) Points of a polygon container are within $R_c$ of $O$** (needs the container in the open hemisphere if $K > 0$).

**(e) Right angles.** Let $F$ be a point, $\ell$ a line through $F$ and $m$ the line through $F$ perpendicular to $\ell$. If $u \in m$ and $Y \in \ell$, then $\mathrm{cs}_K(d(u, Y)) = \mathrm{cs}_K(d(u, F))\mathrm{cs}_K(d(F, Y))$.

*Proof.* Move $F$ to $O$ by an isometry, with $m$ and $\ell$ along the first and second coordinate axes. Then $u = \mathrm{cs}_K(x)O + \mathrm{sn}_K(x)(0, \pm1, 0)$ and $Y = \mathrm{cs}_K(y)O + \mathrm{sn}_K(y)(0, 0, \pm1)$ with $x = d(u, F)$, $y = d(F, Y)$, so $\langle u, Y\rangle = \mathrm{cs}_K(x)\mathrm{cs}_K(y)$, and (a) gives the claim. $\square$

Applied to the right triangle (vertex, midpoint of the opposite side, endpoint of that side) of a unit triangle, with the altitude perpendicular to the side by symmetry, (e) gives $\mathrm{cs}_K(1) = \mathrm{cs}_K(a)\mathrm{cs}_K(1/2)$.

**(f) Separation of two convex polygons.** Let $Q_1, Q_2$ be convex polygons in $S_K$ (in the open hemisphere if $K > 0$) with disjoint interiors. Then the line of some side of $Q_1$ or of $Q_2$ has $Q_1$ on one closed side and $Q_2$ on the other.

*Proof.* By (b) it suffices to prove this for Euclidean convex polygons in the chart. Let $D = Q_1 - Q_2 = \{x - y : x \in Q_1, y \in Q_2\}$, a convex polygon. Its support function is $h_D(\nu) = h_{Q_1}(\nu) + h_{Q_2}(-\nu)$, and its face in direction $\nu$ is the face of $Q_1$ in direction $\nu$ plus the face of $Q_2$ in direction $-\nu$; so every side of $D$ has an outward normal $\nu$ that is an outward side normal of $Q_1$, or such that $-\nu$ is an outward side normal of $Q_2$. First, $0 \notin \mathrm{int}\,D$: otherwise pick $a \in \mathrm{int}\,Q_1$, $b \in \mathrm{int}\,Q_2$; for small $t > 0$, $-t(a - b) \in D$, say $-t(a - b) = x - y$ with $x \in Q_1$, $y \in Q_2$, and then $(x + ta)/(1 + t) = (y + tb)/(1 + t)$ lies in $\mathrm{int}\,Q_1 \cap \mathrm{int}\,Q_2$ (a convex combination with positive weight on an interior point is interior), a contradiction. Since $D$ is the intersection of the closed half-planes of its sides and $0$ is not in its interior, $0$ lies on the closed outer side of some side of $D$, with outward normal $\nu$: $h_D(\nu) \le 0$, i.e. $\max_{Q_1}\nu\cdot x \le \min_{Q_2}\nu\cdot y$. If $\nu$ is an outward side normal of $Q_1$, the line $\{\nu\cdot x = h_{Q_1}(\nu)\}$ of that side has $Q_1$ on its inner and $Q_2$ on its outer closed side; if $-\nu$ is an outward side normal of $Q_2$, the line $\{-\nu\cdot y = h_{Q_2}(-\nu)\}$ of that side has $Q_2$ on its inner and $Q_1$ on its outer closed side. $\square$

**(g) The farthest points of a polygon container are its corners.** From $\langle v, v\rangle = 1$, $v_0^2(1 + K|p(v)|^2) = 1$, so $v_0$ increases with the Euclidean norm $|p(v)|$ for $K < 0$ and decreases for $K > 0$; by (a), $d(O, v)$ is a strictly increasing function of $|p(v)|$. The chart image of $C$ is a Euclidean convex polygon (b). A point of it that is not a corner lies in the relative interior of a segment contained in it (a piece of a side, or a chord), and $|p|^2$ is strictly convex along that segment, so the point is not a maximiser of $|p|$. Hence $d(O, \cdot)$ attains its maximum over $C$, which is $R_c$ by (d), only at the corners.

**(h) The optimum is attained.** Let $M \ge 3$ and suppose that for a sequence $s_n \downarrow s^*$ the container $C(s_n)$ holds two unit $N$-gons with disjoint interiors. Then so does $C(s^*)$.

*Proof.* Write the pieces as $T(c)R(\theta)P_0$ (Section 6) with centre $c \in C(s_1)$ (compact) and $\theta \in [0, 2\pi]$, and pass to a subsequence along which both centres and both angles converge. The vertices depend continuously on $(c, \theta)$ and the wall covectors on $s$, so the limit vertices satisfy $n_j(s^*)\cdot v \le 0$, and the limit pieces lie in $C(s^*)$ (convexity). For a piece with vertices $V_0, \dots, V_{N-1}$ (indices mod $N$) and $n_e = V_{e+1} \times V_e$, a point $x$ is interior if and only if $(n_e\cdot x)(n_e\cdot V_{e+2}) > 0$ for every $e$ ((b): the interior is the intersection of the open sides of the side lines that contain the polygon). If the limit pieces had a common interior point $x$, these finitely many strict inequalities would hold at $x$ for both pieces of the $n$-th configuration for large $n$, contradicting disjointness. For $K > 0$, $s^* \le s_n$ keeps $C(s^*)$ in the hemisphere. $\square$

## 4. Lemma W and the proof of Theorem 1

*Proof of Lemma W.* By (b), $T$ is the intersection of the closed half-planes bounded by its side lines and containing $T$, and $\mathrm{int}\,T$ is the intersection of the corresponding open half-planes. Since $X \notin \mathrm{int}\,T$, some side $e$ has $X$ outside the open half-plane, i.e. on the closed outer side of the line $\ell_e$ of $e$.

Let $c$ be the centre of $T$. In the frame of $T$ the vertices lie in directions $\pi/2 + 2\pi k/N$ from $c$; if $e$ joins vertices $i$ and $i + 1$, its midpoint $F$ lies at distance $\rho_N$ from $c$ in direction $\pi/2 + 2\pi(i + \frac12)/N$, and since $N$ is odd the vertex $u$ with index $i + (N + 1)/2$ lies at distance $R_N$ in the opposite direction. So $u$, $c$, $F$ lie on one geodesic $m$ with $c$ between them, and $d(u, F) = R_N + \rho_N = h_N$. The reflection of $S_K$ in $m$ maps $T$ to itself and $e$ to itself with its endpoints swapped, so it fixes $F$ and maps $\ell_e$ to itself reversing its direction; hence $m \perp \ell_e$ at $F$.

The vertex $u$ is in $T$ and not on $\ell_e$, so it is strictly on the inner side of $\ell_e$; $X$ is on the closed outer side. The chart segment from $u$ to $X$ therefore meets $\ell_e$ at a point $Y$, and by (b) $d(u, X) = d(u, Y) + d(Y, X) \ge d(u, Y)$. By (e), $\mathrm{cs}_K(d(u, Y)) = \mathrm{cs}_K(h_N)\mathrm{cs}_K(d(F, Y))$. For $K < 0$, $\mathrm{cs}_K(d(F, Y)) \ge 1$, so $\mathrm{cs}_K(d(u, Y)) \ge \mathrm{cs}_K(h_N)$ and $d(u, Y) \ge h_N$. For $K > 0$, $\mathrm{cs}_K(h_N) > 0$ by assumption and $\mathrm{cs}_K(d(F, Y)) \le 1$, so $\mathrm{cs}_K(d(u, Y)) \le \mathrm{cs}_K(h_N)$; as $\mathrm{cs}_K$ decreases on $[0, \pi/\sqrt K]$, which contains all distances in the hemisphere, $d(u, Y) \ge h_N$. In both cases $d(X, u) \ge h_N$. $\square$

*Proof of Theorem 1.* Let $T_1, T_2$ be two of the pieces. Their interiors are disjoint, so $O$ is not in the interior of one of them, say $T_1$. For $K > 0$ both lie in the container, hence in the open hemisphere. By Lemma W with $X = O$, some vertex $u$ of $T_1$ has $d(O, u) \ge h_N$. The vertex lies in the container, so $d(O, u) \le R_c$ by (d) (polygon) or $d(O, u) \le r$ by definition (disk). Hence $R_c \ge h_N$ or $r \ge h_N$, and the bounds on the size follow from (c). $\square$

The lower bound uses nothing about $M$; the next section shows when it is sharp.

## 5. Proof of Theorem 2

**The glued pair.** Let $\gamma$ be a direction and $T_1 = T(c_1)R(\theta_1)P_0$ the piece with centre $c_1$ at distance $\rho_N$ from $O$ in direction $\gamma$ and vertex 0 pointing along $\gamma$ ($\theta_1 = \gamma - \pi/2$). The transvection $T(c_1)$ moves points along the geodesic $g$ through $O$ in direction $\gamma$, so vertex 0 of $T_1$ lies on $g$ at distance $\rho_N + R_N = h_N$ from $O$, and the midpoint of the opposite side lies on $g$ at distance $\rho_N$ from $c_1$ on the other side, which is $O$. So $O$ is the midpoint of a side $e$ of $T_1$, and $\ell_e \perp g$ at $O$ (Section 4). Let $\varrho$ be the rotation by $\pi$ about $O$ and $T_2 = \varrho T_1$. The rotation $\varrho$ maps $\ell_e$ to itself and exchanges its two sides, so $T_1$ and $T_2$ lie on opposite closed sides of $\ell_e$ and have disjoint interiors.

Every point $x$ of $T_1$ satisfies $d(c_1, x) \le R_N$: the closed disk of radius $R_N$ about $c_1$ is geodesically convex (for $K > 0$ because $R_N < \pi/(2\sqrt K)$) and contains the vertices, hence their convex hull. So $d(O, x) \le \rho_N + R_N = h_N$, and the same holds for $T_2$.

*(a)* The disk of radius $h_N$ about $O$ contains $T_1$ and $T_2$, and for $K > 0$ it is admissible ($h_N < \pi/(2\sqrt K)$). With Theorem 1, $s^*(K, N, 0, 2) = 2h_N$.

*(b)* Take $\gamma$ the direction of a corner of the regular $M$-gon $C$ with $R_c = h_N$. Since $M$ is even, $\gamma + \pi$ is also a corner direction and $\varrho C = C$. Vertex 0 of $T_1$ is the corner in direction $\gamma$, and vertex 0 of $T_2$ the opposite corner. By hypothesis the other vertices of $T_1$ lie in $C$; then $T_1 \subseteq C$ (convex hull of its vertices, $C$ convex) and $T_2 = \varrho T_1 \subseteq \varrho C = C$. For $K > 0$ the container is admissible: $\mathrm{sn}_K(s/2) = \mathrm{sn}_K(h_N)\sin(\pi/M) < \sin(\pi/M)/\sqrt K$ gives $s < 2\pi/(M\sqrt K)$ (the sine may be inverted because $s/2 \le R_c = h_N < \pi/(2\sqrt K)$). With Theorem 1, $s^* = \mathrm{side}_R(h_N)$.

*Triangles.* For $N = 3$ the vertices of $T_1$ other than vertex 0 are the endpoints of $e$, at distance $1/2$ from $O$ in the directions $\gamma \pm \pi/2$. If $4 \mid M$ these are corner directions ($\gamma + \pi/2 = \gamma + 2\pi(M/4)/M$), and a point at distance $1/2 \le R_c$ from $O$ towards a corner lies on the segment from $O$ to the corner, inside $C$; here $1/2 \le a$ by the triangle inequality ($1 \le a + 1/2$ in the triangle formed by vertex 0, $F = O$ and an endpoint of $e$). If $M \equiv 2 \pmod 4$, the directions $\gamma \pm \pi/2$ are wall normal directions, and the point at distance $1/2$ from $O$ along the normal of a wall is in $C$ if and only if $1/2 \le h$: if $1/2 \le h$ it lies on the segment from $O$ to the midpoint of that side, inside $C$; if $1/2 > h$ it lies beyond the wall line, which the normal geodesic crosses at distance $h$. $\square$

*(c)* Suppose $s^*(K, N, M, 2) = \mathrm{side}_R(h_N)$. By the definition of $s^*$ and nesting (c), every size $s > s^*$ is feasible, so $s_n = s^* + 1/n$ are feasible sizes decreasing to $s^*$, and by (h) the container $C$ with $R_c = h_N$ holds two unit $N$-gons $A$, $B$ with disjoint interiors; say $O \notin \mathrm{int}\,A$. In the proof of Lemma W (with $X = O$, $T = A$), $h_N \le d(u, Y) \le d(u, Y) + d(Y, O) = d(u, O) \le R_c = h_N$ by (d), so equality holds throughout: $d(Y, O) = 0$, so $Y = O$; $\mathrm{cs}_K(d(F, Y)) = 1$, so $Y = F$; and $d(O, u) = R_c$, so $u$ is a corner of $C$ by (g). Thus $O$ is the midpoint $F$ of the side $e$ of $A$ and the opposite vertex $u$ is a corner. Since $O \in A$ and every neighbourhood of a point of $A$ meets $\mathrm{int}\,A$, $O \notin \mathrm{int}\,B$; the same argument gives a side $e'$ of $B$ with midpoint $O$ whose opposite vertex $u'$ is a corner. Near $O$, $A$ contains a half-disk bounded by $\ell_e$ and $B$ one bounded by $\ell_{e'}$ (in the chart, $O$ is an interior point of both sides); two open half-disks about the same point are disjoint only if they are the two halves cut by one line, so $\ell_{e'} = \ell_e$ and $A$, $B$ lie on opposite sides of it. The vertices $u$, $u'$ lie on the perpendicular $m$ to $\ell_e$ at $O$ (Section 4), at distance $h_N$ on opposite sides, so $u' = \varrho u$ and $C$ has two corners in opposite directions; this forces $M$ even. Then $A$ is the piece with a side centred at $O$ and opposite vertex $u$, which is $T_1$ for $\gamma$ the direction of $u$, and $B = \varrho A = T_2$. The dihedral group of $C$ acts transitively on its corners, so the glued pair at the corner $\gamma$ of (b) lies in $C$. So if $M$ is odd, or some vertex of $Q$ lies outside $C$, the assumption fails, and $s^* > \mathrm{side}_R(h_N)$ (the inequality $\ge$ is Theorem 1). $\square$

**Remark (the site's certified records).** The site certifies only configurations with strictly positive clearance, so its records lie strictly above $s^*$. [CALC] For the ten site records covered by Theorem 2(a) or (b) with Proposition 4 (`curved/±1/3/M/2`, $M \in \{0, 4, 6, 8\}$, `curved/-1/5/0/2` and `curved/-1/5/8/2`), record$/s^* - 1$ is between $4.1 \cdot 10^{-11}$ and $9.5 \cdot 10^{-11}$ (`closed_form.py --records`).

## 6. Computer-assisted cases (odd M)

For odd $M$ the bound of Theorem 1 is strict (Theorem 2(c)) but gives no quantitative gap: for `curved/-1/3/5/2` it gives $s^* > 1.0493326196$ while the record is $1.0985727579$.

**Method.** For a case $(K, 3, M)$ with $K = \pm 1$ and $M$ odd:

1. *Upper bound.* The site's certified record (for $M = 7, 9$: our configuration in `upper/`, see below), read as exact binary64 numbers, is re-certified at its side $s_{\mathrm{hi}}$ by the site's own certifier (`python/curved/certify.py`, `certify_configuration`: 256-bit mpmath intervals, transcendental functions from series with remainders in `rigorous.py`, strict containment and strict separation).
2. *Lower bound.* An interval branch-and-bound shows that no two unit triangles with disjoint interiors lie in the container of side $s_{\mathrm{lo}} = s_{\mathrm{hi}}(1 - \delta)$, $\delta \in \{10^{-4}, \dots, 10^{-9}\}$ (rounded to binary64; the gap is recomputed exactly from the binary64 values). By nesting (c), no container of side $\le s_{\mathrm{lo}}$ holds two triangles either, so $s_{\mathrm{lo}} \le s^* \le s_{\mathrm{hi}}$.

*Hypotheses for $K = 1$.* Lemma W needs $h_3 = a < \pi/2$: here $a = \arccos(\cos 1/\cos\tfrac12) \approx 0.9066$. Facts (d) and (f) need the container in the open hemisphere, $s < 2\pi/M$: the checker's test $\mathrm{sn}_K(\rho_{\max}) > \mathrm{sn}_K(s_{\mathrm{lo}}/2)/\sin(\pi/M)$ with $\mathrm{sn}_K \le 1$ gives $\sin(s_{\mathrm{lo}}/2) < \sin(\pi/M)$, hence $s_{\mathrm{lo}} < 2\pi/M$.

**Reduction of the configuration space.** Let $T_1, T_2$ be unit triangles with disjoint interiors in the container $C$ of side $s$.

- *Labelling.* Let $A$ be one with $O \notin \mathrm{int}\,A$ (exists, as in Section 4) and $B$ the other.
- *Symmetry of the container.* Applying an element of the dihedral group of $C$ (rotations and reflections about $O$; a reflected unit triangle is again a unit triangle), the centre of $A$ lies in direction $\varphi_A \in [-\pi/2, -\pi/2 + \pi/M]$.
- *Coordinates.* A piece is $T(c)R(\theta)P_0$ with centre $c = \mathrm{cs}_K(\rho)O + \mathrm{sn}_K(\rho)(0, e(\psi - \pi/2))$ (so $\cos\varphi = \sin\psi$ and $\sin\varphi = -\cos\psi$ exactly) and $T(c)$, $R(\theta)$ as in the site's `certify.transform`. The centre is an interior point of the piece, hence in $C$, so $\rho \le R_c(s)$ by (d).
- *Lemma W.* By Lemma W with $X = O$, some side of $A$ has $O$ on its closed outer side and its opposite vertex at distance $\ge a$ from $O$. Since $P_0$ is invariant under $R(2\pi/3)$, we may relabel the vertices of $A$ (replace $\theta_A$ by $\theta_A + 2\pi i/3$) so that this is the side joining vertices 1 and 2, opposite vertex 0; then $\theta_A \in [0, 2\pi)$. For $B$ the same invariance gives $\theta_B \in [0, 2\pi/3)$.

*Orientation.* For a piece $GP_0$ with vertices $V_k = Gu_k$ and $n_e = V_{e+1} \times V_e$, $n_e\cdot V_{e+2} = \det(V_{e+1}, V_e, V_{e+2}) = \det G \cdot \det(u_{e+1}, u_e, u_{e+2})$. Here $\det G = 1$: $G = T(c)R(\theta)$ preserves the form, so $(\det G)^2 = 1$, and $G$ depends continuously on $(\rho, \psi, \theta)$ with $G = I$ at $\rho = \theta = 0$. So $n_e\cdot V_{e+2}$ has the sign of $\det(u_{e+1}, u_e, u_{e+2})$, which `p2_check.py` proves negative once, in intervals, for $e = 0, 1, 2$; the inner side of each side line is $\{n_e\cdot v < 0\}$.

So the configuration has coordinates $(\rho_A, \psi_A, \theta_A, \rho_B, \psi_B, \theta_B)$ in the root box $[0, \rho_{\max}] \times [0, \pi/M] \times [0, 2\pi] \times [0, \rho_{\max}] \times [0, 2\pi] \times [0, 2\pi/3]$ (upper ends: binary64 numbers proved to be at least $R_c(s_{\mathrm{lo}})$, $\pi/M$, $2\pi$, $R_c(s_{\mathrm{lo}})$, $2\pi$, $2\pi/3$), and its vertices $V^A_k$, $V^B_k$ satisfy:

1. $n_j\cdot V^P_k \le 0$ for every piece $P$, vertex $k$ and wall $j$ (containment);
2. with $n = V^A_2 \times V^A_1$ (the line of the side opposite $V^A_0$, (b)): $n\cdot O \ge 0$ ($O$ is not strictly on the inner side, which is $\{n\cdot v < 0\}$ by the orientation fact);
3. $d(O, V^A_0) \ge a$, i.e. $K(V^A_{0,0} - \mathrm{cs}_K(a)) \le 0$ by (a);
4. by (f), for some side of $A$ or of $B$, with line $n = V_{e+1} \times V_e$ of its owner, the other triangle lies on the closed side not containing the owner; in particular it is false that every vertex has $v_0 > 0$ and, for every one of the six side lines, some vertex $w$ of the other triangle has $n\cdot w < 0$ (all vertices of a configuration in $C$ have $v_0 > 0$, and $n\cdot w < 0$ puts $w$ strictly on the owner's side by the orientation fact).

**The test.** A box of the root box is a *leaf* when one of the following holds on the whole box, i.e. the lower end of an interval enclosure of each stated quantity is $> 0$ (code in brackets); each contradicts one of 1–4, so no configuration has coordinates in a leaf:

- [0] $-n\cdot O = -n_0 > 0$, $n = V^A_2 \times V^A_1$ (contradicts 2);
- [1] $K(V^A_{0,0} - \mathrm{cs}_K(a)) > 0$ (contradicts 3);
- [2] every $V_{k,0} > 0$, and for each of the six side lines $-n\cdot w > 0$ for some vertex $w$ of the other triangle (contradicts 4);
- [$3 + (3p + k)M + j$] $n_j\cdot V^{(p)}_k > 0$ (contradicts 1).

A box that is not a leaf is bisected in the coordinate with the largest weighted width (weights $1, 0.6, 0.6, 1, 0.6, 0.6$; the first on ties) at its binary64 midpoint. The tree is built breadth-first. The leaves tile the root box, so no two triangles fit in the container of side $s_{\mathrm{lo}}$.

**Enclosures and arithmetic.** Each enclosure is the better of the natural interval extension and the mean-value form $f(m) + \sum_i g_i(B)[-r_i, r_i]$ ($m$ the binary64 midpoint, $r_i$ the half-widths rounded up, $g_i(B)$ interval enclosures of $\partial f/\partial z_i$ over the box from forward-mode differentiation; only $\mathrm{cs}_K' = -K\mathrm{sn}_K$, $\mathrm{sn}_K' = \mathrm{cs}_K$, $(\mathrm{cs}_K - 1)' = -K\mathrm{sn}_K$, $\cos' = -\sin$, $\sin' = \cos$ are entered by hand). The constants (wall covectors at $s_{\mathrm{lo}}$, $\mathrm{cs}_K(R_3)$, $\mathrm{sn}_K(R_3)$, $\cos$ and $\sin$ of $\pi/2 + 2\pi k/3$, $\pi$, $\mathrm{cs}_K(a) = \mathrm{cs}_K(1)/\mathrm{cs}_K(1/2)$) are computed by the site's `certify.Geometry` and `rigorous.py` at 256 bits and rounded outward to binary64.

- Search (`p2_search.py`, untrusted): numpy binary64 intervals from the one-piece package (`fiv.py`: each $+, -, \times$ widened by $10^{-14}|x| + 10^{-300}$; $\cos$, $\sin$, $\mathrm{cs}_K$, $\mathrm{sn}_K$, $\mathrm{cs}_K - 1$ from power series with explicit tail bounds).
- Checker (`p2_check.py`, the proof): written separately and does not import the search code or `fiv.py`. Its own interval class rounds every binary64 $+, -, \times$ one ulp outward (`numpy.nextafter`; IEEE operations are correctly rounded, so the error is at most half an ulp). Other primitives it trusts: `float.fromhex`, the conversion of an exact rational (`fractions.Fraction`) or of an mpmath number to binary64 (followed by one `nextafter` step outward), and `numpy.nextafter`. Its output line records the SHA-256 of the site files `rigorous.py` and `certify.py` it loaded (`check.log`). The series are its own (Horner's rule plus the tail bound $2T^n/(f + 2n)!$, valid once $2T \le (f + 2n + 1)(f + 2n + 2)$, with $n$ chosen so the tail is below $2^{-60}$). $\cos$ and $\sin$ of an interval are evaluated about its midpoint, $\cos(m + d) = \cos m\cos d - \sin m\sin d$. The vertices are computed as the matrix $T(\rho, \varphi)$ applied to $R(\theta)u_k$, a different arrangement from the search. No library function is applied to an interval. *Scope of the independence.* The checker shares the search's design (the reduction of Section 6, the test list and codes, the mean-value form, the bisection rule, the constants from the site library); it guards against implementation and rounding errors in the search, not against an error in the reduction itself, which rests on the hand proof above.

**Certificates.** A certificate (`certs/*.npz`) holds the header (case, $s_{\mathrm{lo}}$, root box, weights, level sizes, the upper configuration as exact hexadecimal binary64 numbers), one bit per node in breadth-first order (split or leaf), and one code per leaf. `p2_check.py`:

- recomputes the constants with the site library and checks that the root box covers the reduced space above (lower corner 0, upper ends finite and positive; $s_{\mathrm{lo}}$ finite and positive; $\mathrm{sn}_K(\rho_{\max}) > \mathrm{sn}_K(s_{\mathrm{lo}}/2)/\sin(\pi/M)$, and $\rho_{\max} < 1.5$ for $K = 1$ so that $\mathrm{sn}$ is increasing; the angle ranges against the rigorous $\pi$);
- re-certifies the upper configuration with `certify.certify_configuration` and checks $s_{\mathrm{lo}} < s_{\mathrm{hi}}$; the gap $s_{\mathrm{hi}}/s_{\mathrm{lo}} - 1$ is computed in exact rational arithmetic;
- rebuilds the tree level by level from the split bits with the bisection rule, computing every box itself (no box is read from the certificate), so the leaves tile the root box; the level sizes, the leaf count and the zero padding are consistency checks;
- checks every leaf with its stated test in its own arithmetic; a leaf that fails is bisected up to four more levels and every part must pass the same test;
- raises an exception on any failure (no `assert`).

**Table 6.1.** Proposition 3. $s_{\mathrm{hi}}$ is the site record, or for $M = 7, 9$ the configuration in `upper/` (re-certified in both cases); $s_{\mathrm{lo}} = s_{\mathrm{hi}}(1 - \delta)$ rounded to binary64 (one ulp above that for `curved/-1/3/7/2`; except in the cross-check row); gap $= s_{\mathrm{hi}}/s_{\mathrm{lo}} - 1$ (exact, rounded up); nodes and leaves of the tree; search time on one core at `nice -n 15` (shared machine); replay time of `p2_check.py` (from `check.log`: all nine replayed together, four at a time, on the same shared machine).

| Case | $s_{\mathrm{lo}}$ | $s_{\mathrm{hi}}$ | gap $\le$ | nodes | leaves | search | replay | certificate |
|---|---|---|---|---:|---:|---:|---:|---|
| `curved/-1/3/3/2` | 3.5946996883749534 | 3.594699691969653 | $1.000 \cdot 10^{-9}$ | 35,523,651 | 17,761,826 | 810 s | 418 s | `certs/curved_-1_3_3_2.npz` |
| `curved/-1/3/5/2` | 1.0985727568384978 | 1.0985727579370705 | $1.001 \cdot 10^{-9}$ | 114,353,661 | 57,176,831 | 2703 s | 1631 s | `certs/curved_-1_3_5_2.npz` |
| `curved/-1/3/7/2` | 0.8091995464999175 | 0.809199547309117 | $1.000 \cdot 10^{-9}$ | 174,531,821 | 87,265,911 | 4588 s | 2488 s | `certs/curved_-1_3_7_2.npz` |
| `curved/-1/3/9/2` | 0.6379694520082885 | 0.6379694526462579 | $1.001 \cdot 10^{-9}$ | 204,024,891 | 102,012,446 | 6576 s | 2941 s | `certs/curved_-1_3_9_2.npz` |
| `curved/1/3/3/2` | 1.728319705638267 | 1.7284925548937564 | $1.001 \cdot 10^{-4}$ | 83,600,639 | 41,800,320 | 1862 s | 1291 s | `certs/curved_1_3_3_2.npz` |
| `curved/1/3/5/2` | 1.0037785489980933 | 1.0038789368917824 | $1.001 \cdot 10^{-4}$ | 59,427,467 | 29,713,734 | 1456 s | 910 s | `certs/curved_1_3_5_2.npz` |
| `curved/1/3/7/2` | 0.7119676764636623 | 0.7120388803516975 | $1.001 \cdot 10^{-4}$ | 89,305,467 | 44,652,734 | 2336 s | 1331 s | `certs/curved_1_3_7_2.npz` |
| `curved/1/3/9/2` | 0.5522558917648972 | 0.5523111228771849 | $1.001 \cdot 10^{-4}$ | 75,221,769 | 37,610,885 | 2155 s | 1121 s | `certs/curved_1_3_9_2.npz` |
| `curved/-1/3/4/2` (cross-check, exact value known; here $s_{\mathrm{lo}} = s^*(1 - 10^{-6})$ with $s^*$ the exact value of Theorem 2) | 1.2400683422024794 | 1.2400695823565315 | $1.001 \cdot 10^{-6}$ | 6,141,125 | 3,070,563 | 143 s | 79 s | `certs/curved_-1_3_4_2.npz` |

[CALC] Cost against the gap, `curved/-1/3/5/2` (search only; the $\delta = 10^{-8}$ certificate was also replayed by `p2_check.py`, superseded by its row in Table 6.1): $\delta = 10^{-5}$: 7.1M nodes, 171 s; $10^{-6}$: 9.2M, 223 s; $10^{-7}$: 16.5M, 386 s; $10^{-8}$: 38.9M, 924 s (replay 414 s); $10^{-9}$: 114.4M, 2703 s. Below $10^{-7}$ the node count grows by a factor of 2.4 to 2.9 per decade of $\delta$.

[CALC] **Upper bounds for $M = 7, 9$.** The site had no record for `curved/±1/3/7/2` and `curved/±1/3/9/2`. We ran the site's own solver from 6 random starts (120 s each), then from 8 random starts and 8 starts near the best configuration (300 s each); the best sizes of the two rounds agreed to about $10^{-13}$ (relative). Before certification the size was raised by a relative $10^{-15}$ for `curved/1/3/7/2` and `curved/1/3/9/2`, and for `curved/-1/3/9/2` the centre coordinates were scaled by $1 + 10^{-14}$ and the size raised by $2 \cdot 10^{-14}$, so that the certifier's strict containment and separation tests pass; `curved/-1/3/7/2` passed unchanged. The four configurations (`upper/*.cfg.json`) were certified by the site's certifier, which `p2_check.py` repeats, and posted to the site on 2026-12-08 as its first records for these problems. Each upper bound is only as good as this local optimisation: the gap in Table 6.1 bounds $s^*$ from both sides regardless.

[CALC] **Cost and the open gap $10^{-6}$ for $K = 1$.** For $K = -1$ the search reached $\delta = 10^{-9}$ in 13 to 110 minutes. For $K = 1$ it is much slower: at $\delta = 10^{-6}$ the searches for `curved/1/3/3/2` and `curved/1/3/5/2` were stopped unfinished after 3.5 and 3.9 hours (562,992,457 boxes and 95 levels, and 575,280,817 boxes and 99 levels). The boxes per level oscillate with period 6, and the peak of each cycle was still growing by a factor of about 1.85 per cycle when the searches were stopped (61.5 million boxes at level 96 for `curved/1/3/5/2`), so we cannot estimate how long they would have needed. Table 6.1 therefore gives $10^{-4}$ for the four $K = 1$ cases. No other odd-$M$ case (other $K$, $M \ge 11$, $N \ge 5$) was attempted.

[CALC] Cross-check on a case with a known answer: for `curved/-1/3/4/2` (Theorem 2, $s^* = 1.2400695822720617$) the same search proves no fit at $s^*(1 - 10^{-6})$ (6,141,125 nodes, 143 s; the certificate `certs/curved_-1_3_4_2.npz` replays with `p2_check.py`, gap to the record $\le 1.001 \cdot 10^{-6}$) and does not prove it at $s^*(1 + 10^{-4})$ within $3 \cdot 10^6$ boxes (`selftest.py`).

## 7. Site problems settled

This section is the content of Proposition 4. `closed_form.py` classifies every site problem `curved/K/N/M/2` with $N$ odd ($K$ the ten site values, $N \in \{3, 5, \dots, 99\}$, $M \in \{0, 3, \dots, 10, 12\}$; 4900 problems). Every inequality is decided with the site's interval library; the glued pair of Theorem 2(b) is placed with the site's `certify.transform`, and each of its vertices other than the two far vertices must be strictly inside every wall (the far vertices are the corners by Section 5; they are also checked strictly inside the walls not adjacent to their corner).

| Category | Problems | Status |
|---|---:|---|
| unit $N$-gon does not exist ($K > 0$, $\sqrt K \ge 2\pi/N$) | 940 | rejected by the site |
| $K > 0$ and $h_N \ge \pi/(2\sqrt K)$ | 20 | not covered (includes the site's infeasible `curved/1/5/*/2`) |
| **Theorem 2(a), disk container** | **394** | **exact: $s^* = 2h_N$** |
| **Theorem 2(b) with Proposition 4, $M$ even, glued pair fits** | **80** | **exact: $s^* = \mathrm{side}_R(h_N)$** |
| $M$ even, a vertex of the glued pair strictly outside a wall | 1890 | $s^* > \mathrm{side}_R(h_N)$ (Theorems 1, 2(c)) |
| $M$ odd | 1576 | $s^* > \mathrm{side}_R(h_N)$ (Theorems 1, 2(c)); Proposition 3 brackets $s^*$ for `curved/±1/3/M/2`, $M = 3, 5, 7, 9$ |

The 394 disk cases are every odd $N$ at the seven site curvatures $K < 0$ and at $K = 10^{-6}$, and $N = 3$ also at $K = 1$ and $K = 1.225778283313099$. The 80 polygon cases are $N = 3$ with $M \in \{4, 6, 8, 10, 12\}$ at every site $K$ except `curved/-6.519717439579256/3/6/2` (49 cases), $N = 5$ with $M = 12$ ($K \le -1$, 6 cases), $M = 10$ ($-2.34 \le K \le -1$, 3 cases), $M = 8$ ($K \in \{-1.19, -1\}$), $M = 6, 8, 10, 12$ at $K = \pm 10^{-6}$, and $N = 7, 9, 11$ with $M > N$ even at $K = \pm 10^{-6}$; the full list is in `p2_cases.csv`.

Exact optima $s^*$ at $K = \pm 1$, $N = 3$ (from `p2_cases.csv`, 17 digits, informational):

| $M$ | $K = -1$ | $K = 1$ |
|---|---|---|
| 0 (disk, diameter) | 1.6680504579626613 | 1.815117749371754 |
| 4 | 1.2400695822720617 | 1.1820257513823403 |
| 6 | 0.90312815068387643 | 0.80996261344395644 |
| 8 | 0.70054320795375089 | 0.61264789180088411 |
| 10 | 0.56959617235662968 | 0.49195881403712681 |
| 12 | 0.47895302261187402 | 0.41078254720037458 |

We have not compared the lower bounds of the last two rows of the category table with the bounds the site already serves. On 2026-12-06 the site had records for 10 of the 474 settled problems (the ten of the Remark in Section 5); the other 464 had no record, and the site's served lower bounds were below the exact values (for example 1.1406 for `curved/-1/3/0/2`, exact value 1.6681).

## 8. Remarks and open cases

- Theorem 1 holds for every $P \ge 2$ (any two of the pieces), but for $P \ge 3$ it is weak: it ignores all but one piece.
- $N$ odd is used in Lemma W and in the glued pair: for even $N$ there is no vertex opposite a side, and the farthest vertex from a point of a side is not at a fixed distance. The two-piece problems with even $N$ are not treated here.
- For odd $M$, and for even $M$ when the glued pair does not fit, Theorem 2(c) shows only that the bound of Theorem 1 is strict (the record for `curved/-1/3/5/2` is about 4.7% above it). These cases are open; the eight of Table 6.1 are bracketed, not determined; the branch-and-bound of Section 6 should apply to the others as well, with a cost that grows quickly as $\delta$ shrinks for $K = 1$.

## 9. References

- [P1] joegun, *One regular polygon in a regular polygon of constant curvature* (proof package for `curved/K/N/M/1`, v2, 2026-12-06), github.com/JonathanGun/curved-polygon-containment, `proof.md`, Section 3 (facts (a)–(d) here).
- PolyPack, `docs/spaces/CURVED.md` (model, chart argument, unit pieces, container conventions) and `python/curved/rigorous.py`, `python/curved/certify.py` (interval library and certifier used for the constants and the upper bounds).

## 10. How to check

Requirements: Python 3 with `mpmath` and `numpy`, and the site's `python/curved` directory, found as `../curved` or through the environment variable `POLYPACK_CURVED`; `POLYPACK_RECORDS` is the site's `data/curved/records.json` (`selftest.py` reads it from the PolyPack checkout next to `python/curved`).

```sh
shasum -a 256 -c SHA256SUMS                     # integrity of certificates and scripts
python3 p2_check.py certs/*.npz                 # Table 6.1: replays every certificate (output as in check.log; about 3.4 CPU-hours in all on a shared machine)
python3 closed_form.py --records $POLYPACK_RECORDS  # Section 7 / Proposition 4: categories, p2_cases.csv, record comparison (output as in closed_form.log)
python3 selftest.py                             # tampered certificates rejected; search fails above a known optimum; Lemma W float check (selftest.log)
python3 p2_search.py -1 5 S_LO --cert c.npz     # re-run a search; then attach_upper.py c.npz $POLYPACK_RECORDS
                                                # (for M = 7, 9: attach_upper.py c.npz upper/curved_K_3_M_2.cfg.json)
```

## 11. Changelog

- **Version 2 (2026-12-08).** Proposition 3 extended from `curved/-1/3/5/2` to the eight triangle cases `curved/±1/3/M/2`, $M = 3, 5, 7, 9$ (Table 6.1: $10^{-9}$ for $K = -1$, $10^{-4}$ for $K = 1$); upper configurations for $M = 7, 9$ in `upper/`; the 1-CPU-hour paragraph replaced by the cost note. Methods, checker and search code unchanged from version 1. Checked by two independent AI reviews before publication.
- **Version 1 (2026-12-06).** Before publication the draft was checked by two independent AI reviews (mathematics, code), and revised: Theorem 2(c) (strict bound for odd $M$ and for even $M$ when the glued pair does not fit) with facts 3(g), 3(h); the classification made a computer-assisted Proposition 4; the orientation argument replacing per-box orientation tests; Table 6.1 with the $10^{-9}$ certificate.
