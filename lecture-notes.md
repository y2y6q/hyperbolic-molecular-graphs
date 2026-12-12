# Euclidean and hyperbolic embeddings of a molecular similarity graph
## Metric fit, ball growth and few-shot toxicity prediction on 500 Tox21 molecules

**Yiqun Yin** · MATH 8720, *Curve Complex and Hierarchically Hyperbolic Spaces* · University of Virginia · December 2026

Accompanying notes for the final presentation of 3 December 2026. They follow the
order of the talk and contain the derivations and proofs it states without proof,
the full experimental configuration, and the numbers behind every figure.

Code, data and the scripts that regenerate every number:
<https://github.com/y2y6q/hyperbolic-molecular-graphs>

---

## 0. Summary

A set of molecules can be turned into a finite metric space with no chemistry:
represent each molecule by the multiset of its local substructures, measure overlap
between two molecules by a Jaccard index, join each molecule to its $k$ most similar
neighbours, and take the shortest-path metric of the resulting graph. This note asks
two questions about that metric space, using the tools of §1 of the course.

1. **Is it tree-like?** Measured by Gromov's four-point condition, only mildly:
   $\hat\delta/\operatorname{diam} \approx 0.36$, against $0$ for a tree and $0.50$
   for a cycle, and only a little below the $0.433$ of a square grid.

2. **Does its shape change what a model geometry can do with it?** Yes, substantially,
   and not for the reason I expected. A two-dimensional Poincaré embedding reduces the
   normalised distance error by about 38% relative to a two-dimensional Euclidean
   embedding under matched conditions, and the gap closes completely by dimension 10.
   Across four control graphs the size of that advantage does **not** track $\delta$;
   it tracks the growth rate of balls. Gromov hyperbolicity and exponential growth are
   related but distinct conditions, and here it is growth that does the work.

3. **Does the better fit help the chemistry?** No. In few-shot prediction on two
   independent Tox21 assays the hyperbolic embedding is the *worst* of the four
   distances at dimension 2 — exactly where it fits the metric best — and is
   indistinguishable from the Euclidean one at dimensions 5 and 10. Both lose to
   using the raw similarity with no embedding at all.

The gap between (2) and (3) is the point of the project.

---

## 1. The pipeline of this project, end to end

### 1.1 A molecule is already a graph

A molecule is a finite labelled graph: vertices are atoms labelled by element, edges
are covalent bonds labelled by bond order. No three-dimensional conformation, energy,
or quantum-chemical quantity enters anywhere below.

### 1.2 Step 1 of the pipeline: molecules into features

Fix a radius bound $r_{\max}=2$. For each atom $v$ of a molecule $m$ and each
$r \le r_{\max}$, let $N_r(v)$ be the subgraph induced on the ball of radius $r$
around $v$. Hash each $N_r(v)$ to an integer and reduce modulo $B = 2048$. Define

$$A_m \;=\; \bigl\{\, h(N_r(v)) \bmod B \;:\; v \in V(m),\; 0 \le r \le r_{\max} \,\bigr\} \;\subseteq\; \{0,\dots,B-1\}.$$

So $A_m$ is a set of bits recording which local substructures occur in $m$. This is a
purely combinatorial invariant of the labelled graph. (Implementation: RDKit
`GetMorganFingerprintAsBitVect`, radius 2, 2048 bits.)

### 1.3 Step 2 of the pipeline: features into a similarity

For molecules $i,j$,

$$T(i,j) \;=\; \frac{|A_i \cap A_j|}{|A_i \cup A_j|} \;\in\; [0,1],$$

the Jaccard index on bit sets. $T=1$ means identical substructure profiles; $T=0$
means no shared local environment. Two unrelated drug-like molecules typically sit
near $0.1$, which is what makes a $k$-nearest-neighbour graph non-vacuous.

### 1.4 Step 3 of the pipeline: similarity into a graph

Let $M$ be a finite set of molecules, $|M| = n$. Build $G=(V,E)$ with $V = M$ — **one
vertex per whole molecule, not per atom** — and join $i$ to each of the $k$ molecules
maximising $T(i,\cdot)$, forgetting orientation. Give every edge length $1$ and let
$d_G$ be the shortest-path metric on a connected component.

Three warnings, because all three are easy to get wrong:

- the edges are computed similarities, not chemical bonds;
- $d_G$ is not a physical distance between molecules;
- $d_G$ is only finite within a component, so all analysis stays inside one.

### 1.5 The three conjectures, and the experiment for each

Everything below is organised around three statements made before any of it was
run, and one experiment for each.

**C1. The graph is close to a tree.** Tested in §2.4. **Does not hold:**
$\hat\delta/\operatorname{diam} = 0.357$, against $0.000$ for a tree and
$0.433$ for a square grid.

**C2. Hyperbolic space represents $d_G$ better than Euclidean space of the same
dimension.** Tested in §5.2. **Holds, and only at low dimension:** stress
$0.2069$ against $0.3365$ at two coordinates, with the gap closed entirely by
dimension 10.

**C3. A better metric fit gives a better prediction.** Tested in §7.2.
**Does not hold:** at two coordinates the Poincaré embedding is the worst of
the four distances, on both assays.

C1 fails and C2 holds anyway, so the reason I gave for C2 was wrong even though
C2 itself is true. §6 runs the same fit on four control graphs to find the
reason that does work, and §7.3 explains why C2 does not carry C3.

---

## 2. Gromov's $\delta$, and Experiment 1: the graph is not a tree

### 2.1 Tool 2: Gromov's $\delta$, in two definitions

**Definition 2.1 (thin triangles; course Definition 1.4).** A geodesic metric space
$X$ is *$\delta$-hyperbolic* if for every geodesic triangle with sides
$\gamma_{ab},\gamma_{ac},\gamma_{cb}$,
$$\gamma_{ab} \subseteq N_\delta(\gamma_{ac}\cup\gamma_{cb}).$$

**Definition 2.2 (four-point condition).** For $a,b,c,d \in X$ form the three pair sums
$$S_1 = d(a,b)+d(c,d), \qquad S_2 = d(a,c)+d(b,d), \qquad S_3 = d(a,d)+d(b,c),$$
let $S_{\max} \ge S_{\mathrm{mid}} \ge S_{\min}$ be them in order, and set
$$\delta_4(a,b,c,d) \;=\; \frac{S_{\max}-S_{\mathrm{mid}}}{2}.$$
$X$ satisfies the four-point condition with constant $\delta$ if
$\delta_4 \le \delta$ for all quadruples.

Definition 2.2 needs only the distance function, never a geodesic. That is precisely
why it is the computable one: for a graph the distance matrix is available, geodesics
are not. The two definitions are equivalent for geodesic spaces up to a universal
multiplicative constant (Bridson–Haefliger III.H.1.17); the division by $2$ is the
normalisation that aligns them.

### 2.2 A tree gives $\delta = 0$

**Proposition 2.3.** Let $T$ be a tree with the path metric. Then $\delta_4 \equiv 0$;
equivalently, among $S_1,S_2,S_3$ the two largest are equal.

*Proof.* Take $a,b,c,d \in T$. The subtree spanned by four points has at most two
vertices of degree $\ge 3$; after relabelling, there are $m_1,m_2$ (possibly equal)
with the spanning subtree an "H": $a$ and $b$ attached to $m_1$, $c$ and $d$ attached
to $m_2$, and a path from $m_1$ to $m_2$. Write
$$\alpha = d(a,m_1),\quad \beta = d(b,m_1),\quad \gamma = d(m_1,m_2),\quad
\sigma = d(c,m_2),\quad \tau = d(d,m_2).$$
Every path between two of the four points is forced, so
$$S_1 = (\alpha+\beta)+(\sigma+\tau),$$
$$S_2 = (\alpha+\gamma+\sigma)+(\beta+\gamma+\tau) = \alpha+\beta+\sigma+\tau+2\gamma,$$
$$S_3 = (\alpha+\gamma+\tau)+(\beta+\gamma+\sigma) = \alpha+\beta+\sigma+\tau+2\gamma.$$
Hence $S_2 = S_3 = S_1 + 2\gamma \ge S_1$, so $S_{\max}=S_{\mathrm{mid}}$ and
$\delta_4 = 0$. $\blacksquare$

The converse also holds (a metric with $\delta_4 \equiv 0$ embeds isometrically in a
tree), which is why the four-point condition deserves to be read as "how far from a
tree metric".

### 2.3 How $\delta$ was actually computed

Exact evaluation is $O(n^4)$. We sample $N$ quadruples uniformly without
replacement-in-quadruple and report
$$\hat\delta(G) \;=\; \max_{\text{sampled}} \delta_4 .$$
This is a **lower** bound on the true $\delta$. We report $\hat\delta/\operatorname{diam}(G)$,
since $\delta$ scales with the graph and raw values are not comparable across graphs.
$N = 3\times10^5$ throughout; the balanced tree returns exactly $0.000$, which is the
validation of the estimator.

### 2.4 Experiment 1: the graph is not a tree

| graph | $\hat\delta_{\max}$ | diameter | $\hat\delta/\mathrm{diam}$ | fraction with $\delta_4=0$ |
|---|---|---|---|---|
| balanced tree ($b=3$, $h=5$) | 0.00 | 10 | **0.000** | 1.00 |
| **molecule similarity graph** | 2.50 | 7 | **0.357** | 0.38 |
| $16\times16$ grid | 13.00 | 30 | 0.433 | 0.47 |
| cycle $C_{200}$ | 50.00 | 100 | 0.500 | 0.50 |

The molecule graph is nearer the grid than the tree. By the hypothesis I started with
— that tree-likeness is what makes hyperbolic space pay — curvature should not help
much here. §5 shows that it does, and §6 explains why the hypothesis was the wrong one.

---

## 3. Which space do the coordinates go in

### 3.1 The Euclidean plane

$\mathbb{R}^d$ with $d_E(u,v) = \lVert u-v\rVert_2$.

### 3.2 Tool 1: the Poincaré disk

Let $B^d = \{z \in \mathbb{R}^d : \lVert z\rVert < 1\}$ carry the conformal metric
$$g_z \;=\; \left(\frac{2}{1-\lVert z\rVert^2}\right)^{\!2} g^{E},
\qquad\text{i.e.}\qquad ds = \frac{2\,\lvert dz\rvert}{1-\lVert z\rVert^2}.$$
This is the ball model of hyperbolic space, of constant sectional curvature $-1$. Its
distance is
$$d_H(u,v) \;=\; \operatorname{arcosh}\!\left(1 + \frac{2\lVert u-v\rVert^2}{(1-\lVert u\rVert^2)(1-\lVert v\rVert^2)}\right).$$

**The boundary is infinitely far.** Along a radius from the origin,
$$d_H(0,x) \;=\; \int_0^{\lVert x\rVert} \frac{2\,dt}{1-t^2} \;=\; 2\operatorname{artanh}\lVert x\rVert \;=\; \log\frac{1+\lVert x\rVert}{1-\lVert x\rVert} \;\xrightarrow[\ \lVert x\rVert \to 1\ ]{}\; \infty .$$
That one integral is the entire content of the phrase "boundary at infinity". It is
consistent with the displayed formula: putting $u=0$, $v=x$,
$$\operatorname{arcosh}\!\left(1+\frac{2\lVert x\rVert^2}{1-\lVert x\rVert^2}\right)
= \operatorname{arcosh}\frac{1+\lVert x\rVert^2}{1-\lVert x\rVert^2}
= 2\operatorname{artanh}\lVert x\rVert,$$
using $\cosh 2t = \dfrac{1+\tanh^2 t}{1-\tanh^2 t}$.

Geodesics are the diameters together with the circular arcs meeting $\partial B^d$
orthogonally. The boundary sphere is not part of the space.

### 3.3 The motivation for trying hyperbolic space: volume

In $\mathbb{H}^2$ with curvature $-1$, the circle and disc of radius $r$ satisfy
$$\lvert \partial B_r\rvert = 2\pi\sinh r, \qquad \lvert B_r\rvert = 2\pi(\cosh r - 1) \;\sim\; \pi e^{r},$$
while in $\mathbb{R}^2$
$$\lvert \partial B_r\rvert = 2\pi r, \qquad \lvert B_r\rvert = \pi r^2 .$$

A $(b+1)$-regular tree has $\lvert S_\ell\rvert = (b+1)b^{\ell-1}$ vertices at distance
$\ell$ from a root: exponentially many. Exponentially many points at distance $\ell$
need exponentially much room at radius $\ell$. The Euclidean plane supplies only
polynomially much, so any embedding must compress; hyperbolic space supplies exactly
the right order of magnitude.

This is the mechanism. Note carefully what it is a statement about: **volume growth**,
not $\delta$-hyperbolicity. §6 is the consequence of taking that distinction seriously.

The counting is not only a heuristic; it is an obstruction.

> **Proposition 3.1.** Let $T$ be the rooted tree in which every vertex has $3$
> children, with the edge metric $d_T$. For no $n$ is there a map
> $f : V(T) \to \mathbb{R}^n$ and constants $K \ge 1$, $C \ge 0$ with
> $$\tfrac1K\,d_T(x,y) - C \;\le\; \lVert f(x)-f(y)\rVert \;\le\; K\,d_T(x,y) + C
> \qquad\text{for all } x,y \in V(T).$$

*Proof.* Suppose such $f, K, C$ exist. Put $s = \lceil K(C+1)\rceil$ and let $m > s$.
The tree has $3^{\,m-s}$ subtrees rooted at depth $m-s$; choose one vertex of depth
$m$ in each, giving a set $A$ with $\lvert A\rvert = 3^{\,m-s}$. Two distinct elements
of $A$ lie in different subtrees, so their meet has depth at most $m-s$ and
$d_T \ge 2s \ge s$.

By the lower bound, for $x \ne y$ in $A$,
$$\lVert f(x)-f(y)\rVert \;\ge\; \tfrac{s}{K} - C \;\ge\; 1,$$
so $f(A)$ is $1$-separated. By the upper bound every point of $f(A)$ lies in the ball
$B\!\left(f(r_0), Km + C\right)$ about the image of the root. The open balls of radius
$\tfrac12$ about the points of $f(A)$ are therefore disjoint and contained in
$B\!\left(f(r_0), Km + C + \tfrac12\right)$, so comparing volumes in $\mathbb{R}^n$,
$$3^{\,m-s} \;\le\; \left(2Km + 2C + 1\right)^{n}.$$
The left-hand side grows exponentially in $m$ and the right-hand side polynomially,
so the inequality fails for large $m$. $\blacksquare$

The same tree *does* embed quasi-isometrically in $\mathbb{H}^2$, by the standard
construction placing the depth-$m$ vertices on the circle of radius proportional to
$m$; there the circumference $2\pi\sinh m$ grows fast enough to keep them apart.

Two warnings about what Proposition 3.1 gives. It is asymptotic — the contradiction
needs $m$ large — and my data is a set of 500 points, on which the definition above
is satisfied by every map (§4.1). It motivates the experiments; it does not decide
them.

### 3.4 External calibration: WordNet

Nickel and Kiela (NeurIPS 2017) embedded the WordNet noun hierarchy (82,115 nouns,
743,241 hypernymy edges) and report reconstruction MAP:

| dimension | 5 | 10 | 20 | 50 | 100 | 200 |
|---|---|---|---|---|---|---|
| Euclidean | 0.024 | 0.059 | 0.087 | 0.140 | 0.162 | 0.168 |
| Poincaré | **0.823** | **0.851** | **0.855** | **0.860** | **0.857** | **0.870** |

Five hyperbolic dimensions beat two hundred Euclidean ones. Two things to take from
this: the advantage is a *low-dimensional* phenomenon, and the object there is a
hierarchy by construction. A similarity graph is not, so this table is a ceiling
rather than an expectation.

---

## 4. Tool 3: stress, and why I do not use quasi-isometry

### 4.1 Why I do not use quasi-isometry

**Definition 4.1 (course Definition 1.13).** $f:(X,d_X)\to(Y,d_Y)$ is a
*$(K,C)$-quasi-isometric embedding* if for all $i,j \in X$,
$$\frac{1}{K}\,d_X(i,j) - C \;\le\; d_Y\bigl(f(i),f(j)\bigr) \;\le\; K\,d_X(i,j) + C,
\qquad K\ge1,\ C\ge0 .$$
$K$ controls multiplicative stretching, $C$ forgives bounded additive error at small
scale — which is the whole point of coarse geometry.

**Proposition 4.2.** If $X$ is finite, then *every* map $f : X \to Y$ is a
quasi-isometric embedding.

*Proof.* Put
$$C \;=\; \max\Bigl\{\max_{i\neq j} d_X(i,j),\ \max_{i\neq j} d_Y\bigl(f(i),f(j)\bigr)\Bigr\} < \infty$$
and $K=1$. The left inequality reads $d_X(i,j) - C \le d_Y(f(i),f(j))$, and its left
side is $\le 0 \le$ its right side. The right inequality reads
$d_Y(f(i),f(j)) \le d_X(i,j)+C$, and its left side is $\le C \le$ its right side.
$\blacksquare$

So "there exist $K$ and $C$" is true of the Euclidean and the hyperbolic embedding
alike and distinguishes nothing. Quasi-isometry is a statement about spaces of
infinite diameter — Cayley graphs, $\mathbb{H}^n$, the curve complex. My graph has
diameter $7$. **No quasi-isometry claim is made anywhere in this project**, and the
reason is Proposition 4.2, not modesty.

### 4.2 What is reported instead

Given coordinates $z_i$ and the optimal scale $s$ of §4.3, define for each pair the
realised distortion ratio and the best constant that works with $C=0$:
$$\rho_{ij} = \frac{s\,d_M(z_i,z_j)}{d_G(i,j)}, \qquad
K_0 = \max\Bigl(\max_{i\neq j}\rho_{ij},\ \bigl(\min_{i\neq j}\rho_{ij}\bigr)^{-1}\Bigr).$$
$K_0$ is a number, comparable between the two geometries. We also report the
**order-inversion rate**: the probability, over random pairs of pairs, that
$d_G(a,b) < d_G(c,e)$ while $s\,d_M(z_a,z_b) > s\,d_M(z_c,z_e)$. That quantity turns
out to matter more downstream than $K_0$ does.

### 4.3 Tool 3: stress, and why the scale must be free

Fix a set $P$ of vertex pairs, used identically by both geometries. Define
$$\operatorname{Stress} \;=\; \min_{s>0} \sqrt{\frac{\sum_{(i,j)\in P}\bigl[s\,d_M(z_i,z_j)-d_G(i,j)\bigr]^2}{\sum_{(i,j)\in P} d_G(i,j)^2}}.$$

*Symbols.* $z_i$ is the position of molecule $i$, in $\mathbb{R}^d$ or in $B^d$;
$d_M$ is the metric there, $M \in \{E,H\}$; $P$ is the shared pair set; $s>0$ is one
global scale.

**Why $s$ must be free.** In hyperbolic geometry curvature and scale are not
independent: the space of curvature $-c$ is the space of curvature $-1$ with all
distances multiplied by $1/\sqrt{c}$. Fixing $s$ would therefore silently fix the
curvature at exactly $-1$, which is an arbitrary choice the Euclidean arm does not
have to make. Letting $s$ vary makes the comparison about shape rather than about an
accidental unit.

**Closed form.** Minimising the numerator over $s$,
$$\frac{d}{ds}\sum_{(i,j)\in P}\bigl(s\,m_{ij}-g_{ij}\bigr)^2 = 2\sum m_{ij}\bigl(s\,m_{ij}-g_{ij}\bigr) = 0
\;\Longrightarrow\;
s^\star = \frac{\sum_{(i,j)\in P} m_{ij}\,g_{ij}}{\sum_{(i,j)\in P} m_{ij}^2},$$
writing $m_{ij}=d_M(z_i,z_j)$, $g_{ij}=d_G(i,j)$. Substituting $s^\star$ makes the
objective scale-invariant, so it can be optimised directly. The denominator
$\sum g_{ij}^2$ is Kruskal's stress-1 normalisation: it makes the number
dimensionless and comparable across graphs of different size.

### 4.4 Optimisation

Coordinates are free parameters optimised with Adam, learning rate $0.05$, 3000 steps,
on all $\binom{n}{2}$ pairs. For the hyperbolic arm the ball constraint is removed by
the diffeomorphism
$$v \;\longmapsto\; z = \frac{\tanh\lVert v\rVert}{\lVert v\rVert}\,v \;:\; \mathbb{R}^d \to B^d,$$
so the optimisation is unconstrained and no projection step is needed. Both arms get
the same dimension, the same pair set, the same optimiser and the same step count.

---

## 5. Experiment 2: the disk wins in two dimensions

### 5.1 Configuration

| | |
|---|---|
| dataset | Tox21 (MoleculeNet), assays SR-MMP and NR-AhR |
| molecules | 500, sampled uniformly from those labelled for the assay |
| features | Morgan, radius 2, 2048 bits (RDKit) |
| similarity | Tanimoto |
| graph | $k=5$ nearest neighbours, undirected, unit edge lengths |
| working graph (SR-MMP) | 500 vertices, 1837 edges, one component, diameter 7, mean degree 7.3 |
| labels | 74 positive of 500 (14.8%) |
| $\delta$ sampling | $3\times10^5$ quadruples |
| embeddings | dimensions 2, 5, 10; Adam, lr 0.05, 3000 steps |

Effect of $k$ on the SR-MMP graph:

| $k$ | edges | components | largest | diameter |
|---|---|---|---|---|
| 3 | 1 119 | 1 | 500 | 12 |
| **5** | **1 837** | **1** | **500** | **7** |
| 10 | 3 611 | 1 | 500 | 5 |
| 20 | 7 209 | 1 | 500 | 4 |

$k=3$ is sparse and stringy; by $k=20$ the graph is nearly complete and the diameter
has collapsed to 4, so the metric carries almost no information. $k=5$ keeps one
component and a usable diameter.

### 5.2 Results

| dim | geometry | stress | Spearman $\rho$ | $K_0$ ($C=0$) | order inversions |
|---|---|---|---|---|---|
| 2 | Euclidean | 0.3365 | 0.620 | 53.6 | 0.207 |
| 2 | **Poincaré** | **0.2069** | 0.588 | **38.1** | 0.224 |
| 5 | Euclidean | 0.1810 | 0.753 | 16.2 | 0.135 |
| 5 | **Poincaré** | **0.1573** | 0.766 | **5.6** | 0.127 |
| 10 | Euclidean | 0.1275 | 0.847 | 12.0 | 0.075 |
| 10 | Poincaré | 0.1275 | 0.847 | 10.9 | 0.075 |

Three observations.

1. At dimension 2 the hyperbolic fit removes about 38% of the normalised distance
   error and cuts $K_0$ substantially. This is the low-dimensional advantage Nickel
   and Kiela report on WordNet, reproduced on an object that is not a hierarchy.
2. By dimension 10 the advantage is gone. The float32 numbers above agree to three
   decimals, but they are not the right instrument: a second float32 run put the
   hyperbolic arm at $0.1298$. Five float64 fits from independent random starts
   resolve it — the gap is $+0.0005 \pm 0.0003$, positive on all five seeds, so the
   disk is *reproducibly* worse at dimension 10, by about $0.4\%$ of the stress.
   The sign is consistent; the size is negligible. With enough dimensions the
   Euclidean space has all the room it needs, the curvature stops paying, and the
   extra constraint of a bounded model costs a little.
3. **The order-inversion rates are essentially equal at every dimension.** The
   hyperbolic embedding is metrically better but not ordinally better. §7 shows this
   is exactly what the prediction experiment goes on to find.

### 5.3 The checks behind the numbers

At dimension 2 the fitted hyperbolic points crowd the boundary: median
$\lVert z\rVert = 0.9994$, with 65% beyond $0.999$. There $1-\lVert z\rVert^2 \sim 10^{-3}$
and float32 has little precision left, so the result deserves a check rather than
trust. Refitting in float64 with a clamp of $10^{-15}$ instead of $10^{-7}$:

| dim | gap (float32) | gap (float64) |
|---|---|---|
| 2 | $-0.1296$ | $-0.1293$ |
| 5 | $-0.0237$ | $-0.0241$ |
| 10 | $+0.0001$ | $+0.0004$ |

and over five random seeds in float64 at dimension 2 the gap has mean $-0.129$ with
standard deviation $0.008$, never approaching zero. The advantage is real, and the
boundary crowding is not a pathology: it is the optimiser using the region where
hyperbolic space actually has its volume.

---

## 6. Experiment 3: the gain does not follow $\delta$

Fit both geometries, at dimension 2 and with an identical budget, to four graphs
spanning the range of $\delta$. A single fit is not stable enough to quote — see §9 —
so each row is five float64 fits from independent random starts, reported as
mean $\pm$ standard deviation of the difference.

| graph | $\hat\delta/\mathrm{diam}$ | Euclidean stress | Poincaré stress | difference (5 fits) |
|---|---|---|---|---|
| balanced tree | 0.000 | 0.2872 | 0.1285 | $-0.1586 \pm 0.0140$ |
| **molecule graph** | **0.357** | 0.3378 | 0.2085 | $\mathbf{-0.1290 \pm 0.0090}$ |
| $16\times16$ grid | 0.433 | 0.0966 | 0.0983 | $+0.0017 \pm 0.0005$ |
| cycle $C_{200}$ | 0.500 | 0.1203 | 0.1242 | $+0.0039 \pm 0.0014$ |

(Stress columns are the seed-0 fit; the difference column is the five-fit summary.
The Euclidean fits are stable to four decimals across seeds — the variation is
entirely in the hyperbolic arm, where the optimiser can park points near the
boundary.)

Curvature pays on the tree and on the molecule graph, and pays nothing on the grid
and the cycle, where it is in fact marginally worse — what one expects when an
optimiser is handed freedom it does not need. The two negative rows are separated
from the two positive ones by far more than the spread across seeds, so the ordering
is not an artefact of a lucky start.

**This breaks the hypothesis as stated.** By $\delta$, the molecule graph ($0.357$) is
closer to the grid ($0.433$) than to the tree ($0.000$), yet it behaves like the tree.
Tree-likeness is not the variable that explains the stress column.

### 6.1 Experiment 3, continued: the gain follows ball growth

Let $\lvert B_r\rvert$ denote the mean, over all centres, of the number of vertices
within distance $r$.

| graph | $\lvert B_r\rvert$, $r=1\ldots6$ | fitted growth base | stress gain |
|---|---|---|---|
| balanced tree | 3, 7, 13, 24, 41, 72 | 1.81 | $-0.159$ |
| **molecule graph** | **8, 42, 155, 354, 479, 499** | **4.31** | $-0.129$ |
| $16\times16$ grid | 5, 12, 22, 34, 48, 63 | 1.45 | $+0.002$ |
| cycle $C_{200}$ | 3, 5, 7, 9, 11, 13 | 1.06 | $+0.004$ |

The two graphs where curvature pays are exactly the two whose balls grow fast. The
molecule graph reaches 71% of its vertices by radius 4; the grid needs radius 13 and
the tree radius 10 to cover the same fraction, and the cycle needs 71.

This is precisely the argument of §3.3, and it is a statement about growth, not about
$\delta$. What negative curvature supplies is **room for exponential expansion**. A
tree needs it. So does a small-diameter, rapidly expanding similarity graph, which is
what a $k$-nearest-neighbour graph on 500 molecules turns out to be. A grid does not.

So the conjecture I began with was right in its conclusion and wrong in its reason:
I said *hierarchy*, and what actually mattered was *volume growth* — the more general
condition, which I had in fact already written down in §3.3 without noticing that it
was the one doing the work.

**Caveat.** This is an observed association across four graphs, not a theorem. I do
not have a bound from growth rate to achievable stress in a fixed model space, and
the two statistics are not independent in general. It is a hypothesis the data
support, stated as such.

---

## 7. Experiment 4: no better prediction

### 7.1 Step 4 of the pipeline: distances into a score

Let $S \subset V$ be a small *support set* whose labels $y_i \in \{0,1\}$ are visible,
and let $q \notin S$ be a *query* whose label is never used. Predict
$$\hat p_q \;=\; \frac{\sum_{i\in S} \exp\bigl[-d_M(z_q,z_i)/\tau\bigr]\, y_i}
{\sum_{i\in S} \exp\bigl[-d_M(z_q,z_i)/\tau\bigr]}, \qquad \tau>0 .$$

This is Nadaraya–Watson kernel regression with kernel $\exp(-d/\tau)$. Its two limits
are worth stating:

- as $\tau \to 0^+$ the weights concentrate on $\arg\min_{i\in S} d_M(z_q,z_i)$, so
  $\hat p_q$ becomes the nearest-neighbour label;
- as $\tau \to \infty$ all weights tend to $1$, so $\hat p_q$ tends to the mean label
  of the support set, i.e. the class prior.

In between, $\tau$ trades trusting the nearest neighbour against averaging out noise.

**Why deliberately this trivial.** The predictor has no learnable parameters at all.
Its only input is a distance. Therefore any difference between the two arms must come
from the geometry, and cannot be hidden inside model capacity. The cost of this choice
is that the absolute numbers are far from the state of the art; that is not what the
experiment is for.

**Protocol.** 2-way, 10-shot: support sets of 10 positive and 10 negative molecules
drawn at random, all remaining labelled vertices as queries, 200 repeats, identical
splits across all four metrics. $\tau$ swept over
$\{0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10\}$ with the best reported per metric. Distance
matrices are normalised by their mean so $\tau$ means the same thing in each.
No label is used in building the graph or either embedding.

### 7.2 Results

**Tox21 SR-MMP**, ROC-AUC:

| metric used for $d$ | dim 2 | dim 5 | dim 10 |
|---|---|---|---|
| **Tanimoto, no embedding** | **0.674** | **0.674** | **0.674** |
| graph shortest path | 0.645 | 0.645 | 0.645 |
| Euclidean embedding | 0.607 | 0.664 | 0.660 |
| Poincaré embedding | 0.564 | 0.663 | 0.660 |

**Tox21 NR-AhR** (independent assay, graph rebuilt from scratch, same pipeline):

| metric used for $d$ | dim 2 | dim 5 | dim 10 |
|---|---|---|---|
| **Tanimoto, no embedding** | **0.740** | **0.740** | **0.740** |
| graph shortest path | 0.665 | 0.665 | 0.665 |
| Euclidean embedding | 0.640 | 0.643 | 0.658 |
| Poincaré embedding | 0.609 | 0.648 | 0.659 |

Both assays tell the same story. At dimensions 5 and 10 the two geometries are
indistinguishable: the gap sits well inside one standard deviation (about
$0.05$–$0.06$ across repeats). At dimension 2 they are not — there the hyperbolic
arm is the *worst* of the four, on both assays ($0.564$ against $0.607$;
$0.609$ against $0.640$), precisely where it fit the metric a third better.

And both embeddings lose to the raw Tanimoto similarity. Passing through a graph and
then through a low-dimensional embedding is a lossy operation, and here the loss costs
more than the geometry gains.

### 7.3 Why the gain does not reach the prediction

Two reasons, one measured and one structural.

**Measured: stress is global, prediction is local.** Stress integrates squared error
over all $\binom{500}{2} \approx 125{,}000$ pairs. The predictor only ever consults
the *order* of 20 distances from one query to its support set. An embedding can repair
long-range distances while leaving the local ordering untouched — and that is exactly
what the order-inversion column of §5.2 shows: $0.207$ Euclidean against $0.224$
hyperbolic at dimension 2, essentially equal at every dimension. The prediction result
was already visible in the geometry table, read correctly.

**Structural: the ceiling was set in §1.** Structural similarity is not activity
similarity. *Activity cliffs* — pairs of molecules differing by a single atom whose
biological activity differs completely — are a standard phenomenon in medicinal
chemistry. Tanimoto calls such a pair near-identical; so does the relation graph; so
does every embedding of that graph. No amount of metric fidelity recovers information
the graph never encoded. The ceiling on this task is set by the construction in §1.4,
not by the choice of model space in §3.

---

## 8. Conclusion: the gain stops at the geometry

**Supported by the experiments.**

1. The molecule similarity graph is only mildly tree-like:
   $\hat\delta/\operatorname{diam} = 0.357$, between a tree ($0.000$) and a cycle
   ($0.500$), and close to a grid ($0.433$).
2. Under matched conditions a 2-dimensional Poincaré embedding nevertheless preserves
   the graph metric far better than a 2-dimensional Euclidean one (stress $0.207$
   against $0.337$), and the gap closes entirely by dimension 10. Verified in float64
   across five seeds.
3. Across four control graphs the size of that advantage tracks ball growth, not
   $\delta$. Negative curvature buys room for exponential expansion, which this graph
   needs and a grid does not.
4. None of it transfers to few-shot prediction. At dimension 2 the hyperbolic
   embedding is the worst of the four distances; at dimensions 5 and 10 the two
   geometries are indistinguishable; and both lose to raw structural similarity, on
   two independent assays.

**Not supported, and not claimed.**

- No quasi-isometry statement is proved; by Proposition 4.2 it would be vacuous.
- Not the claim that hyperbolic representations are useless for molecular property
  prediction. One graph construction, one deliberately trivial predictor, dimensions
  up to 10, two assays.
- Small $\delta$ would not, on its own, imply that chemical properties are
  hierarchically organised.
- §6.1 is an association over four graphs, not a theorem.

**Questions I would ask next.**

- Is there a clean bound from the growth rate of a finite metric space to the stress
  achievable in a fixed model space? The data suggest one exists; I cannot prove it.
- Would a relation graph built from scaffold hierarchy or reaction paths, rather than
  fingerprint similarity, be genuinely tree-like — and would the geometric advantage
  then reach the prediction as well?
- The HHS distance formula expresses distance as a sum of subsurface projections. If a
  molecular relation graph has several independent "coordinate directions", a single
  constant curvature may be the wrong model space from the start, and a hierarchically
  hyperbolic target would be the natural next object to try.

---

## 9. Reproducing the numbers

```
python run_experiment.py --task SR-MMP --n 500 --dims 2,5,10 --epochs 3000 --repeats 200
python run_experiment.py --task NR-AhR --n 500 --dims 2,5,10 --epochs 3000 --repeats 200
python growth.py
python verify_numerics.py
python check_controls.py
python make_figures.py
python build_deck.py
```

| file | contents |
|---|---|
| `molgeom.py` | fingerprints, Tanimoto, kNN graph, $\delta$ estimator, embeddings, stress, few-shot |
| `run_experiment.py` | the main experiment; writes `results/results_<task>.json` and `results/coords_<task>.npz` |
| `growth.py` | ball-growth profiles; writes `results/growth.json` |
| `verify_numerics.py` | float64 re-fit and seed sweep of the molecule graph; writes `results/numerics_check.json` |
| `check_controls.py` | float64 re-fit of the control graphs, five random starts; writes `results/controls_seeds.json` |
| `make_figures.py` | every figure in the talk, each drawn at its exact on-slide size |
| `build_deck.py` | the 25-slide deck, every number read from `results/` |

**On reproducibility.** The graph, $\delta$ and the few-shot splits are
bit-reproducible from the seed. The embedding fits are not: two runs of
`run_experiment.py` with identical settings agree to three decimals on the molecule
graph but land in visibly different local minima on the cycle (gap $+0.005$ against
$+0.044$). That is why §6 reports the mean and standard deviation of five float64
fits rather than a single number.

---

## 10. AI use

These notes, the slides and the code in the repository were produced with the help
of a large language model (Anthropic's Claude). This section says where, so that a
reader can tell which parts of the work are mine.

**Code.** Every Python file in the repository was written with Claude: the pipeline
of §1 (fingerprints, Tanimoto, the $k$-nearest-neighbour graph), the $\delta$
estimator of §2.3, the two embeddings and the stress objective of §4, the
few-shot predictor of §7.1, the control and verification scripts behind §5.3
and §6, the figure scripts, and the toolkit that generates the slide deck. I
specified what each piece had to compute and checked its output against what I
expected; I did not write the code line by line.

**Experiments and numbers.** The questions in §0, the choice of data set, the
four control graphs and the few-shot protocol of §7.1 are mine. Every number in
these notes and on the slides is read from the JSON files in `results/` by a script
rather than typed in by hand, and a separate script re-derives each quoted number
from those files and reports any mismatch.

**Slides.** The deck is generated by a Python script rather than edited slide by
slide. Claude wrote that script and drafted the text on the slides; I decided what
each slide had to say and rewrote the lines that were wrong or unclear.

**This document.** Drafted with Claude from my outline and from the result files,
then revised by me. The proofs --- Proposition 2.3, Proposition 3.1, Proposition 4.2
and the two in the appendix --- were drafted by Claude and checked by me against the
definitions used in the course.

**What did not come from a model.** The choice of topic and the question itself, the
decision to connect the course material to molecular representation, the reading of
what the results mean, and the presentation in class.

---

## References

1. A. Wright. *Lecture Notes, Math 797: Coarse Geometry and Teichmüller Theory*, §1. (Course main reference.)
2. M. Bridson and A. Haefliger. *Metric Spaces of Non-Positive Curvature*. Springer, 1999. (III.H.1 for the equivalence of the hyperbolicity definitions.)
3. M. Gromov. Hyperbolic groups. In *Essays in Group Theory*, MSRI Publ. 8, 1987.
4. M. Nickel and D. Kiela. Poincaré embeddings for learning hierarchical representations. *NeurIPS*, 2017. arXiv:1705.08039.
5. D. Sulu, L. Di Fruscia and J. M. Weber. Structural hierarchy and geometry in molecular representation learning. arXiv:2608.29886, 2026.
6. X. Zhuang et al. Graph sampling-based meta-learning for molecular property prediction. *IJCAI*, 2023. arXiv:2306.16780.
7. W. Ju et al. Few-shot molecular property prediction via hierarchically structured learning on relation graphs. *Neural Networks* 163, 2023.
8. Z. Wu et al. MoleculeNet: a benchmark for molecular machine learning. *Chemical Science* 9, 2018. (Tox21.)
