# Two tests for attainment of Gromov–Hausdorff distance

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial solution to Noah Schweber's [MathOverflow 434611](https://mathoverflow.net/questions/434611), pending independent review.*

## 1. Statement

For complete metric spaces $X,Y$, write $X\trianglelefteq Y$ if for every complete $Z$ for which the extended Gromov–Hausdorff distance from $X$ to $Z$ is attained by common isometric embeddings, the same holds with $Y$ in place of $X$. Must compactness pass from $X$ to $Y$?

**Theorem.** Let $Y$ be infinite and uniformly discrete. Divide distances by their positive infimum over distinct points, and let $D$ be the resulting diameter. Assume $D<3$. Each of the following conditions suffices for $X\not\trianglelefteq Y$ for every compact $X$.

1. No two points are at distance $1$.
2. There is $\eta>0$ with no distance in $(2-\eta,2)$, and no distance in $(1,3/2+\eta)$.
3. There is $\eta>0$ with no distance in $(2-\eta,2)$, and $Y$ has no infinite subset with all distinct points at distances strictly greater than $1$.

In particular this answers the compactness implication affirmatively for **every metric obtained from a simple graph** by giving distance $1$ to adjacent vertices and $2$ to other distinct vertices, with arbitrary cardinality. No homogeneity, local finiteness, or graph connectivity is needed. The general problem remains open.

Scaling all three spaces preserves attainment, so throughout we work in the normalized metric. Call a set *independent* if all distances between different members exceed $1$. The important part of the argument is that one can use **two different choices of $Z$**. The first, tested at distortion $1$, forces a partition of $Y$ into sets of improved diameter. The second, tested just below $1$, turns this partition into an obstruction. An infinite family of distinguished centers needs a separate compactness argument because their mutual distances will exceed all other distances in the test space.

The motivation comes from the [Left to Solve discussion](https://lefttosolve.com/p/mo-434611), particularly @mariebks on stars with short final steps for $D<2$ (note 2583352), @JohnnyHBomb on layers and anchors, and @alinamuliak on compact comparators over finite sets of fibers (note 3021729). We give all needed arguments here.

## 2. Attainment and compact comparators

Use distortion units, so the optimal value $e(U,Z)$ is twice the infimum of the Hausdorff distances in common embeddings. All nonempty spaces used below are bounded. In any such embedding at Hausdorff distance at most $t/2$, each point has a partner at ambient distance less than $t/2+\epsilon$ for every $\epsilon>0$. For any two such pairs,
$$
 |d_U(u,u')-d_Z(z,z')| \le t+\epsilon+\epsilon'.
 \tag{1}
$$
Conversely, a relation with dense projections and distortion at most $t>0$ realizes a bound $t/2$. Keep both given metrics and use cross distances
$$
 \inf_{(v,w)\ \text{related}} d_U(u,v)+t/2+d_Z(w,z),
$$
where the infimum applies to the entire sum. The distortion bound prevents a shortcut through the opposite space, giving the triangle inequalities. Density gives the Hausdorff bound. In particular there are onto correspondences of distortion at most $e(U,Z)+1/n$ by taking sufficiently good near partners. Existence of an optimal correspondence is never assumed.

If $X$ is empty, it attains against every nonempty $Z$ at infinity. All choices of a finite number of anchors below can then use one anchor. Otherwise let $X$ be nonempty compact, and put $e=e(X,Z)$. Arbitrarily large sets in $Z$ with mutual distances at least $c-\epsilon$, for every $\epsilon>0$, give $e\ge c$ by total boundedness and (1).

**Finite family lemma.** Suppose $Z$ is partitioned into finitely many nonempty blocks of diameter at most $c>0$, and distances between different blocks depend only on their indices. Assume $e\ge c$. In each block provide $M$ anchors, each at distance $c$ from every other point of its block, where $X$ has a cover by $M$ sets of diameter at most $c$. Then $X$ attains against $Z$.

Indeed, project correspondences approaching $e$ to $X$ times the finite index set and take closures. Pass to a subsequential Hausdorff limit in this compact product, using the compactness of the nonempty closed subsets of a compact metric space. The two projections remain onto. Each limit fiber in $X$ has diameter at most $e+c$, and between distinct fibers the distortion bound holds for every pair against the prescribed interblock distance. These statements follow by approximating both points along the same subsequence. In each fiber split the cover into nonempty pieces, using at most $M$, and assign each piece to a separate anchor. Relate every remaining point of that block to a single chosen point of the fiber. Within a piece the diameter is at most $c\le e$. Between different anchors or an assigned anchor and a remaining point use the bound $e+c$. The resulting correspondence proves the assertion.

**Infinite family lemma.** Suppose there are infinitely many blocks, each with a center and at least one other point, called a satellite. The distance between different centers is $b$. Every satellite has distance at most $A<b$ to all points of $Z$, and exactly $A$ to every point in another block. In each block the minimum center-to-satellite distance is the same $h>0$ and is attained. Then $X$ attains against $Z$.

Indeed $e\ge b$ and $\operatorname{diam}X\le e+b$. For each $x\in X$ there exists $w_x\in X$ with
$$
 d_X(x,w_x)\le e+h,\qquad d_X(w_x,u)\le e+A\quad(u\in X).
 \tag{2}
$$
In a correspondence of distortion $e+1/n$ or less, if $x$ is paired to a satellite take $x$ itself as the approximate $w_x$. If paired to a center take any partner of a satellite at distance $h$ from that center. Both inequalities hold with an extra $1/n$ by surjectivity. Pass to a convergent subsequence for this fixed $x$.

Assign a countable dense subset of $X$ to distinct centers, one point per center, and use any point of $X$ on the remaining centers. In a block whose center receives $x$ put $w_x$ on all satellites. Distances in $Z$ are at most $e$. For the other direction of the distortion bound use the diameter estimate for two centers, (2) for a center and satellite of the same block and for any interblock pair involving a satellite, and equality of the two assigned values for satellites of the same block. This relation has dense projections, as required.

## 3. The first test

Assume distance $1$ is attained, one of conditions 2 and 3 holds, and $X\trianglelefteq Y$. Decrease $\eta$ as necessary to have $0<\eta<1/4$. If there exists an infinite independent set, extend such a set to a maximal one $P$. Otherwise take any maximal independent set $P$, necessarily finite. By maximality we can partition $Y$ into $B_p$, $p\in P$, with
$$
 p\in B_p,\qquad d(p,y)\le 1\quad(y\in B_p).
$$
Each has diameter at most $2$.

Form one block over each $p$, with layers $n=1,2,\ldots$ consisting of copies of $B_p$. Within a layer $n$ give distinct points distance $1-1/(4n)$, and use distance $1/2$ between layers in the same block.

* If $P$ is infinite, add a center in each block at distance $1/2$ from every point of every layer in that block. Interblock distances are $2$ except between centers, where they are $9/4$.
* If $P$ is finite, use instead $M$ anchors per block at distance $1$ from all other points of their block, choosing $M$ by the finite family lemma for $c=1$. All interblock distances are $2$.

Within a block the nonzero distances lie in $[1/2,1]$. A difference of interblock distances at a fixed outside point is at most $1/4$, and three distinct blocks pose no triangle problem. Thus the test space $Z_1$ is uniformly discrete and complete. Compact $X$ attains by the infinite family lemma or the finite family lemma. In the finite case at least one $B_p$ is infinite, giving $e\ge 1$ by the high layers.

At stage $n$, map layer $n$ of every block to $B_p$ by its labels and all other points to $p$. This surjection has distortion at most $1+1/(4n)$. Two active points of one block are at most $2$ apart in $Y$. For one active and one inactive point of that block use the radius bound $1$. Between blocks the image distances lie in $[1,D]$, and for two centers they exceed $3/2$ by condition 2 when the centers are present. This proves the estimate.

Consequently $Y$ has an embedding against $Z_1$ at Hausdorff distance at most $1/2$. For each $y\in Y$, all sufficiently good partners are in one block, since two partners at errors less than $1/4$ have mutual distance less than $3/2$. Every block arises, since any point of that block has arbitrarily good partners in $Y$.

**Strict diameter step.** Within any one block, the set of $y$ having arbitrarily good partners among the layers has all pairwise distances strictly below $2$. Otherwise fix a pair at distance at least $2$. Every pair of sufficiently good layer partners must be distinct and in the same layer by (1), since different layers are only $1/2$ apart. Fixing first one partner and then one for the other point forces a single layer index for both tails. Its diameter is strictly below $1$, contradicting (1) as the two errors tend to zero. This is the reason for using different within-layer and between-layer distances.

When $P$ is infinite, partners at the center of a block also have limiting distance at most $3/2$ from the whole block on the $Y$ side. Thus each block gives a set of diameter at most $2-\eta$ by the gap below $2$. For a representative choose a point of $Y$ paired with the center at error less than $\min(\eta/2,1/12)$. By (1) against arbitrarily good partners of any other member of its block, its distance to that member is less than $3/2+\eta$. By the gap above $1$ this is at most $1$. Representatives for different blocks are strictly more than $1$ apart by (1) and the distance $9/4$.

When $P$ is finite, split each block on the $Y$ side into the points with arbitrarily good layer partners and the remaining points grouped by a recurring anchor. Finiteness ensures that such an anchor exists. Each anchor part has diameter at most $1$. Again all resulting pieces have diameter at most $2-\eta$. Within each nonempty piece choose a maximal independent subset, necessarily finite. Assign the points of the piece to representatives from this subset at distance at most $1$, assigning each representative to itself.

We have obtained a partition into nonempty sets $F_i$ with representatives $q_i\in F_i$ satisfying
$$
 \operatorname{diam}F_i\le 2-\eta,\qquad d(y,q_i)\le 1\quad(y\in F_i).
 \tag{3}
$$
Either the partition is finite or the representatives are independent with mutual distances at least $3/2+\eta$.

## 4. The second test

Take $r<1$ sufficiently close to $1$ that
$$
 r>9/10,\qquad 2r>2-\eta,\qquad 1+2r>D.
$$
Write $a=1-r$, $L=r/2$, $A=1+r$. In block $i$ start with a center. For each $y\in F_i$ and each positive integer $n$, attach a separate branch of length $L$ to the center. Its final step has length
$$
 b_n=a-a/(4n),
$$
and the preceding length $L-b_n$ is divided into $k$ equal steps, with the same integer $k>L/a$ throughout. Use only the subdivision vertices, with tree distances. These steps all have lengths strictly below $a$ and uniformly bounded away from zero. Attach also one short leaf of fixed length $h>0$ less than both $(L-a)/k$ and $a/4$ to the center. Block diameters are at most $r$.

For infinitely many blocks, use interblock distance $A$ except between centers, where it is $A+h/2$. For finitely many blocks use constant interblock distance $A$, and in each block add $M$ anchors at distance $r$ from every other point of the block, using $c=r$ in the finite family lemma. This defines a complete metric $Z_2$. Within each block the triangle inequality survives adjoining the anchors. Interblock variations at a fixed outside point are at most $h/2$ in the infinite case and zero in the finite case, and distances within a block are less than $A$. Compact $X$ attains in the infinite case by the infinite family lemma with minimum $h$, and in the finite case by the finite family lemma since infinitely many branch endpoints in one block have mutual distances $r$.

At stage $n$ send just the endpoints labeled $(y,n)$ to $y$, sending all other vertices in the block to $q_i$. This is onto $Y$. Within a block two distinct active endpoints have distance $r$ and their images are at most $2-\eta<2r$ apart. An active endpoint is at distance at least $b_n$ from every inactive point and its image is within $1$ of the representative. Inactive points cause no other constraint. Between blocks use $1\le d_Y\le D<1+2r$, and for the extra $h/2$ between centers use the strict representative gap. Thus distortion is at most $r+a/(4n)$.

An attaining embedding would give a surjection $f:Z_2\to Y$ of distortion at most $r$. Indeed for errors below $(1-r)/3$ the partners of a fixed $z$ are all the same, by (1) and the separation $1$ of $Y$. These partner sets are nested and nonempty, and every $y$ occurs. Send the errors to zero in (1).

Now $f$ is constant along every branch and on the short leaf, since each step is shorter than $1-r$. With finitely many blocks, the finitely many extra anchors still leave only a finite image. With infinitely many blocks the image consists of the center images, any two of which are separated by at least $1+h/2$. This contradicts the existence of a pair at distance $1$ in $Y$. Both cases contradict $X\trianglelefteq Y$.

## 5. The unattained infimum

For completeness here is a direct test when $1$ is the infimum but is never realized. Choose $r$ as in Section 4 with only the conditions $r>9/10$ and $1+2r>D$. Write $a=1-r$, $A=1+r$, and $m=\lfloor r/a\rfloor+1$. Use a path of $m$ steps of length $a$ with its path metric and add $|Y|$ anchors at distance $A$ from all other points. The path diameter satisfies $r<ma\le 1$. This is a complete metric.

For any $\epsilon>0$, choose $u,v$ with $d(u,v)<1+\epsilon$ and $u\ne v$. Send the first $m$ path vertices to $u$ and the last to $v$. Send the anchors bijectively to the remaining points. The distortion is at most $r+\epsilon$ since $1-a=r$ and $D<A+r$. As above, attainment would give a genuine surjection of distortion at most $r$. The path would collapse since adjacent images have distance at most $1$, contradicting $ma>r$.

Finally $X$ attains. For nonempty $X$ we have $e\ge A$ and $\operatorname{diam}X\le e+A$. A fixed path vertex has, by compactness and near-optimal correspondences, a limiting partner $w$ at distance at most $e+A$ from all of $X$. Assign the whole path to $w$ and a dense set of $X$ to the anchors, repeating points if needed. This has distortion at most $e$, concluding the proof.

## 6. Limits of the argument

A pairwise strict bound below $2$ need not give a uniform gap below $2$ for an infinite set. The second test needs a common $r<1$. Also, the radius supplied by the center of the first test before using a spectral gap is only $3/2$ plus arbitrarily small error. Finally $D<3$ supplies $D<1+2r$ in the second test. These limitations leave cases including arbitrary graph metrics of diameter three, more general uniformly discrete spaces and non-discrete spaces outside the scope of this result.
