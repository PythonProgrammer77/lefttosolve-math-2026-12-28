# A restriction on spaces which occur in each of their separators

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial answer to W. Holsztyński's [MathOverflow question 121967](https://mathoverflow.net/questions/121967), awaiting independent review.*

## 1. Result

Call a set a separator of a space if it is closed and its complement is disconnected. The question asks for a separable metrizable space $X$ of at least two points such that every separator of $X$ contains a homeomorphic copy of $X$.

**Theorem.** If such an $X$ exists, it is punctiform. In fact, every connected subspace of $X$ of more than one point must admit continuous maps to *each* of the triod compactifications of a ray constructed in Section 2 with image containing the whole ray and at least one point of its remainder.

Here punctiform means containing no compact connected subspace of more than one point. In particular there is **no compact example**, nor can a candidate contain even one nondegenerate continuum of any kind. The question for arbitrary separable metrizable spaces remains open in this paper.

The argument uses a common-image obstruction of the type introduced by Waraszkiewicz. For background on the common model problem and triod remainders see [*Open retractions of indecomposable continua, II*](https://www.researchgate.net/publication/398603810_Open_retractions_of_indecomposable_continua_II). We prove the needed obstruction directly. The main construction below concerns how to impose it by successive **separators**. A map into a thin exceptional set can stay entirely on the part inserted at an earlier stage. We therefore continue the construction on those parts too, including the vertices of each triod.

Here is the strategy. Work in a countable product of circles. For a connected test space $C$ which cannot meet both the ray and the remainder in one continuous image in a prescribed compactification, we first modify the ambient space over a set of codimension two so that its full preimage admits only constant continuous maps from $C$. We apply this operation successively within one coordinate level. Cutting $X$ first by the level, then by an appropriate coordinate inside it, will give the contradiction.

## 2. A family with no compact common model

In the plane let $T$ be the union of three unit segments from the origin in directions $e_0,e_1,e_2$ spaced by $120$ degrees. For each infinite binary string $\alpha$ make a continuous walk $w_\alpha:[0,\infty)\to T$. On $[j,j+1]$ go linearly out along $e_{j\bmod 3}$ and back, reaching length $l_j$ at the midpoint. For even $j$ take $l_j=1$. For $j=2i+1$ take $l_j=(1+\alpha_i)/2$. Define
$$
 W_\alpha=\{(w_\alpha(t),(1+t)^{-1}):t\ge0\}
                \ \cup\ (T\times\{0\}).
$$
This is the closure of the displayed ray since each full arm is visited arbitrarily late. It is a compact connected metric space.

**Lemma 1.** For a compact connected metric space $C$, at most countably many $W_\alpha$ are continuous images of $C$.

*Proof.* Regard the maps as taking values in $T\times[0,1]$ with the maximum of Euclidean distance and vertical distance. Two surjections $f,g$ for different strings cannot be uniformly less than $1/8$ apart. Write $t,u$ for their ray parameters where defined. If $|t-u|=3/2$, the points are on different arms, or one is at the origin. At least one parameter has distance at least $1/4$ from the integers, so at least one length is at least $1/4$. Their distance is at least $1/4$. Thus equality $|t-u|=3/2$ is impossible.

Take the first differing excursion and write $m$ for its midpoint. Suppose $f$ has the full length there. No point with $t=m$ and $|u-m|\le 3/2$ is possible. Indeed the only encounter with this arm there for $g$ has length at most $1/2$. Now the subset where both parameters are finite, $t<m$ and $|t-u|<3/2$, is open and also closed. Its parameters stay bounded, and the finite boundary equalities have just been excluded. It contains a point with $t=0$, since there the other height is greater than $7/8$, and it omits a point with $t=m$. This contradicts connectedness.

The space of continuous maps from a compact metric space to $\mathbb R^3$ with the uniform metric is separable, for instance by Stone–Weierstrass applied to a countable family of distance functions separating points. This proves the lemma. $\square$

For the next sections fix a connected space $C$ and one $\alpha$ such that **no continuous map** $C\to W_\alpha$ meets both the ray and the remainder. Write $W=W_\alpha$ and $w=w_\alpha$. This choice is always possible for compact connected metric $C$. Indeed an image meeting both parts contains a whole tail of the ray by connectedness of its height projection and hence the triod by compactness. If this tail starts at $t_0$, map $[t_0,t_0+1]$ linearly onto $[0,t_0+1]$, send earlier parameters to zero, and keep the rest of the ray and the triod fixed. This gives a surjection, excluded for some $\alpha$ by Lemma 1. Even without compactness this adjustment gives the full ray and retains any points of the remainder that were present.

## 3. A local modification in two normal coordinates

Let $P=(S^1)^{\mathbb N}$ with any compatible metric. We will work in open coordinate neighborhoods of subsets of $P$. The standard local parameters on a finite number of circles, together with the unrestricted remaining circles, give product coordinates. In particular, an open subset of a finite-dimensional manifold times a tail of this product has a countable basis of arbitrarily small open cylinders whose closures are contained in the given charts. We use round balls in finitely many real local coordinates, leaving the remaining circles unrestricted. The boundary in the chart is a sphere times the unused circles, with an explicit signed radial coordinate through it. We may always take at least two real coordinates by including more circles.

Here is the local operation. There is an ambient chart in which a set $S$ is given by $v=0$ in coordinates $(b,t,v)$, where $v\in\mathbb R^d$, $d\ge 2$, and $t$ is a real variable. The part to modify is
$$
 L=\{t=0,\ v=0\},
$$
with $b$ ranging over a parameter space $B$. We allow variable open coordinate widths. In our applications $B$ is an open subset of a sphere times a tail of circles. The ambient chart is open and covers $L$. We assume $L$ closed relative to that chart. We may shrink it about $L$ as needed.

We construct a continuous surjection $T_*:P\to P$, arbitrarily uniformly close to the identity, with the following features.

* It is the identity outside the chart. Off $L$ there is exactly one preimage for each target point, with continuous inverse there. Over $L$ the preimage is a copy of $B\times T$ in the chart.
* Over $v=0$, for $t$ sufficiently near zero, the single preimage at $t\ne0$ has two normal coordinates which, after a continuous positive rescaling depending on $b$, follow the walk $w$ towards infinity as $t\to0$. The same rescaling at $t=0$ identifies the fiber with $T$.

For details, first work in the disk of radius three. There are continuous maps $H_s$ of that disk into itself, fixing its boundary, for $0\le s\le1$. For $s>0$ they are homeomorphisms, $H_1$ is the identity, and for $0<s\le 1/2$
$$
 H_s^{-1}(0)= w(1/s-2).
$$
At $s=1/2$ the prescribed point is zero since $w(0)=0$. The map $H_0$ collapses precisely $T$ to zero and is one-to-one elsewhere.

To see this, in each radial direction $\xi$ let $R_u(\xi)$ be the radius of the closed $u$-neighborhood of $T$, $0<u\le 1$. A ray cuts this neighborhood in an initial interval. In fact the distance to $T$ along the ray is the minimum of the distances to three segments issuing from zero. Each is nondecreasing and strictly increasing once positive, as seen by projecting to the segment. This also gives continuity of $R_u$ for $u>0$ by uniqueness of the positive-distance level, and strict increase in $u$. Continue $R_u$ linearly from $R_1$ to $R_2=3$. Map $R_u(\xi)\xi$ to $(3u/2)\xi$ and send $T$ to zero. This is $H_0$, continuous also at $T$.

For $0<s<1$, keep that rule outside the region of radii $R_{2s}$ and map the region homeomorphically to the disk of radius $3s$, respecting the boundary rule. More explicitly, first normalize radii by $R_{2s}$ to the unit disk. Let $p$ be the resulting point for the desired preimage of zero, which for $s\ge1/2$ is taken to be zero. This varies continuously since $w(0)=0$. The self-homeomorphism $z\mapsto z+(1-|z|)p$ of the unit disk fixes its boundary and sends zero to $p$ by coning the boundary from the interior point $p$. Apply its inverse and multiply by $3s$. The formulas agree on the boundary, extend continuously to the identity at $s=1$, and change $H_0$ by at most $6s$ uniformly as $s\to0$.

Now write $v=(u,z)$ with $u\in\mathbb R^2$ and $z\in\mathbb R^{d-2}$. Choose a positive continuous scale $\lambda(b)$ so that
$$
 |t|\le\lambda(b),\quad |u|\le 3\lambda(b),\quad |z|\le\lambda(b)
$$
lies inside the chart. On this region preserve $b,t,z$ and replace $u$ by
$$
 \lambda(b) H_s(u/\lambda(b)),\qquad
 s=\min(1,\max(|t|,|z|)/\lambda(b)).
$$
Use the identity elsewhere. We use the convention $|z|=0$ in dimension two.

For precision about patching, choose the entire displayed box within any prescribed small ambient distance of $(b,0,0)$, and also at distance from this center less than one quarter of the center's distance to the complement of the chart. The latter constraint can be omitted for a global chart. Such scales exist by continuity, first with constant positive bounds locally in $b$, then using a locally finite partition of unity on the metrizable parameter space to take a positive continuous minorant. At a limit outside the chart the displacements tend to zero. At an interior boundary in the chart the formulas give the identity. This proves global continuity. The fiber description follows from the disk construction. Continuity of the inverse on the singleton fibers follows also from compactness of $P$. Over $L$, the coordinates on $B\times T$ are precisely $b,u/\lambda(b)$.

## 4. Detecting contact with the new triod

We spell out the crossing argument, since maps completely contained over $L$ will require further treatment.

Suppose a continuous map of $C$ into $P$ projects by $T_*$ into $S$, in the chart above, near every point projected into $L$. In particular, around those points in the domain, the projection satisfies $v=0$. Then if the projected image meets $L$ and also leaves it, one can obtain a forbidden map to $W$ provided the contact takes place away from the ends of the chart. More precisely, it suffices that the points of $C$ projected into $L$ form a relatively closed subset and have an open neighborhood mapping into the $v=0$ sheet in the chart.

Here are the details. Let this closed subset be $F$ and take an open neighborhood $V$ as specified, small enough that $s=|t|/\lambda(b)<1/2$ throughout it. Choose a continuous cutoff $\chi:C\to[0,1]$ equal to one on a neighborhood of $F$ and zero off a smaller closed neighborhood contained in $V$. Throughout we take $C$ metrizable. This follows by taking nested neighborhoods with closures inside $V$ and using the distance formula for separating closed sets. On $F$ map to $(u/\lambda(b),0)$ using the source-side normal coordinate. On $V\setminus F$ take the ray point of parameter
$$
 \chi(1/s-2).
$$
Off $V$ use the point of parameter zero. This is continuous on $F$ by the formula for $H_s^{-1}(0)$ and the fact that the height tends to zero. Thus it is impossible to meet both $L$ and its complement in this situation.

## 5. Composing small modifications

We use the following elementary convention twice. Let $P_0,P_1,\ldots$ be copies of $P$ with the same metric, and let $T_n:P_{n+1}\to P_n$ be continuous surjections which we are free to take as uniformly close to the identity as required at that step. Write $p_{i,n}=T_i\cdots T_{n-1}$ for the map to stage $i\le n$, with $p_{n,n}$ the identity. Require
$$
 \sup_x d(p_{i,n}T_n x,p_{i,n}x)<\epsilon\,2^{-n-1}
                  \quad (0\le i\le n).
$$
This is possible by uniform continuity of finitely many maps. The uniform limits $p_i=\lim_n p_{i,n}:P\to P_i$ are continuous surjections, $p_i=T_i p_{i+1}$, and $d(p_i(x),x)\le\epsilon 2^{-i}$. Surjectivity follows by taking a convergent subsequence of preimages of any fixed target point. In particular if a map to $P$ is constant after each $p_i$ then it was constant.

If a point at some stage has just one possible successive preimage at every later stage, then its fiber under $p_i$ is a singleton. Indeed all later coordinates $p_n$ are then fixed, and they converge to the identity. In particular a point which is fixed with unique preimage at every later step keeps this property in the limit. Every $p_i$ has continuous inverse on its singleton fibers by compactness.

## 6. Replacing a set of codimension two

**Lemma 2.** Suppose $S$ is a locally closed subset of $P$ with product coordinates in an ambient neighborhood giving $S$ by $v=0$, $v\in\mathbb R^d$, $d\ge2$. Its parameter space is an open subset of a finite-dimensional manifold times a tail of circles. It suffices that the stated coordinates hold over a variable-width neighborhood of the zero section. Assume a closed set $F_0$ disjoint from $S$ contains $\overline S\setminus S$. Then there is a continuous surjection $p:P\to P$, as uniformly close to the identity as prescribed, such that

* every point outside $S$ has a single preimage, and the points of $F_0$ are fixed with unique preimage,
* every continuous map $C\to p^{-1}(S)$ is constant.

In this lemma $C$ is the connected test space of Section 2. The ambient coordinates need only be topological. The manifolds used as parameter spaces have countable bases.

*Proof.* We apply Section 5, using the modification of Section 3. Details of the scheduling and of the charts follow.

At stage zero start with $S$ as one piece, called the initial family. A newly created family will always be the entire inverse image of a selected locus $L$ under **one** modification. At the stage of its creation it therefore has coordinates $B\times T$. It has a piece for each open arm of $T$ and a piece for each of its four vertices (including the center). Each piece has product normal coordinates in the ambient space. Indeed the open arms use the coordinate along a straight segment of the rescaled $u$-plane, with the transverse coordinate, $t$ and $z$ as normals. For a vertex use both coordinates of the rescaled plane relative to that vertex as well as $t,z$. In particular the normal dimension stays at least two. At the creation stage the open arms are relatively open in the family and the union of the vertices is relatively closed. The initial family has just one piece.

At the birth stage $j$ of a family, record for each piece a countable basis of open cylinders as in Section 3, with closures inside the piece in its parameter chart. Choose them with compact closures so small that for every $0\le i\le j$ their closures have image of diameter less than $2^{-j}$ under $p_{i,j}$. This is possible by continuity and by taking small chart balls in enough coordinates. Take the boundary of each such cylinder as a scheduled test. These are boundaries **in the piece**. In an open arm, in particular, the closed cylinder stays away from the vertices.

The pending tests of each piece are processed in order, interleaving the lists so each test eventually occurs. For example assign a serial number to each new list and in round $n$ process the next item of each existing list of number at most $n$. At any finite stage only finitely many lists have been created. If no work is left use identities.

The part of a piece still under test is identified with the open subset of its birth coordinates obtained by deleting its previously tested boundaries. At a test take the portion of its recorded boundary still present in this open subset. If empty, do nothing. Otherwise this is $L$. There is a signed radial coordinate $t$ across it within the piece, from the spherical boundary in the finitely many chart variables. Restrict this collar to variable widths if earlier deletions require it. Together with the normal coordinates of the piece this gives precisely the chart of Section 3 over $L$. Perform the modification. Remove $L$ from the piece under test, continuing on its complement, and start a new family on the full preimage of $L$ at the next stage. Tests on an old piece use its recorded coordinates, with the previous boundaries deleted, irrespective of any new families.

Here is a verification that the chart identifications used in this procedure persist. Maintain a finite increasing filtration of the closed set
$$
 p_{0,n}^{-1}(F_0\cup S)
$$
by closed sets starting with $F_0$, so that its successive differences are exactly the pieces still under test, allowing empty differences. Initially this holds. Write the difference under modification as $F_j'\setminus F_{j-1}'$ in the current filtration. The selected locus $L$ is relatively closed in this difference. Thus $F_{j-1}'\cup L$ is closed. Keep the chart of the modification disjoint from $F_{j-1}'$. This fixes the entire lower closed set with singleton fibers. Its pieces are literally unchanged as ambient subsets, so their former charts are still available. They need not be pulled back through the modification.

For the new filtration take inverse images and insert the inverse image of $F_{j-1}'\cup L$ just above $F_{j-1}'$, subdividing the new family first by its four vertex pieces, then by the three open arms. These steps give closed sets since the vertex pieces are relatively closed, and each arm is relatively closed after the vertices are removed. The remaining portion of the tested piece and all higher pieces have charts pulled back by a homeomorphism on the open complement of the preimage of $F_{j-1}'\cup L$. Indeed the original chart can be restricted to that open complement on the target side before pulling back, since all its points of interest lie there. Section 3 and compactness give the homeomorphism on this complement. These identifications change no parameter on a surviving piece. This proves the induction. It also proves that each change is over $S$ in stage-zero coordinates and is the identity on $F_0$.

For each actual modification the chart over the current wall is obtained by intersecting the old product neighborhood with the complement of the protected lower closed set and narrowing the coordinate widths. This works over the entire surviving part of the wall, since it is relatively closed in the tested piece and that piece is the zero section in the chart. In particular, an earlier deletion imposes no uniform positive collar-width requirement.

Use the limits in Section 5 and put $p=p_0$. The assertion about singleton fibers outside $S$ follows immediately. To prove the other assertion suppose $f:C\to p^{-1}(S)$ is continuous. Write $f_i=p_i f$.

We follow the image starting in the initial family. More generally suppose $f_j(C)$ lies in a family at its birth stage $j$. If it meets an open arm choose that piece. If it meets no open arm then connectedness puts it in a single vertex piece. In the initial family take the sole piece.

Consider the earliest test in that chosen piece whose **recorded** boundary meets $f_j(C)$, if there is one. Before that test the points of $f_j(C)$ lying in the chosen piece have unique lifts there, with unchanged birth coordinates. No test of another piece can change their coordinates or give them multiple preimages. At the chosen test, say at stage $n$, the points of $C$ mapping into $L$ by $f_n$ are exactly those mapped by $f_j$ into this recorded boundary. This is a nonempty closed subset of $C$ since the recorded boundary is compact in the birth space. Near these points the projection is in the sheet of the tested piece. In the open-arm case this follows from relative openness in the family and the avoidance of all earlier tested boundaries of this arm. In the vertex case the entire image was in the vertex piece. Thus Section 4 applied to $f_{n+1}$ shows that **all** of $f_n(C)$ lies in $L$. We can pass to the newly created family at stage $n+1$.

If there is no such test, the birth image is a singleton. Otherwise choose two different image points, one in the chosen piece, and a basis cylinder containing this one and missing the other even in its closure. This cylinder is relatively open in the family in the open-arm case and open on the space containing the image in the other cases. Connectedness forces the image to meet its recorded boundary, a contradiction. The singleton never meets a later modification locus, so $f$ is constant by Section 5.

Finally, if we pass to new families infinitely often, their birth indices $j$ tend to infinity. At every such birth followed by another passage, the entire birth image lies on one recorded boundary. Hence each earlier image $f_i(C)$, $i\le j$, has diameter at most $2^{-j}$. This makes every $f_i$ constant and proves the lemma. $\square$

## 7. Two cuts

Suppose $X$ is as in the question. It is connected by taking the putative empty separator. Moreover every nonempty open subset of $X$ contains a copy of $X$. Indeed take two disjoint nonempty open balls with closures in the given open subset, and use the boundary in $X$ of the first ball. Its complement has the ball and the nonempty exterior of its closure as relatively open sides. Such balls exist since a connected nontrivial metric space has no isolated points.

Assume that $X$ contains a connected subspace $C$ of more than one point with the obstruction of Section 2. Embed $X$ in $P$ so that its first coordinate stays in an arc with angular coordinate in $[-1,1]$ and takes both values $-1$ and $1$. One can use a continuous function separating two points for this coordinate and the usual countable distance coordinates for the embedding in the other factors. Denote the embedding by $i$.

In $P_0$ write $H$ for the level of angle zero in the first coordinate. Inside $H$ enumerate the closed sets $D_m$ obtained by prescribing one of the other circle coordinates to equal a point of a fixed countable dense subset of the circle. Include every such coordinate and every point of the dense subset.

Use a **new** sequence as in Section 5. At stage $m$ the earlier levels $\bigcup_{k<m}D_k$ have closed full preimage $F_0$ under $p_{0,m}$. Off this earlier union the map $p_{0,m}$ is a homeomorphism on the full preimage, by induction. Apply Lemma 2 to
$$
 S=p_{0,m}^{-1}\left(D_m\setminus\bigcup_{k<m}D_k\right)
$$
with this protected $F_0$. The two specified circle coordinates give the required normal chart in the complement of the earlier union, with variable widths, pulled back by that homeomorphism. The new map fixes $F_0$ with unique preimages. This proves the induction and permits any prescribed smallness at each stage. Take the limit $p=p_0$ so close to the identity that the first coordinate of $p\circ i$ stays in the arc of angles $(-2,2)$ and still takes both signs.

For later use put
$$
 E_m=p^{-1}\left(D_m\setminus\bigcup_{k<m}D_k\right).
$$
Every continuous map $C\to E_m$ is constant. Indeed projection to stage $m+1$ makes it constant by Lemma 2, and thereafter these points are protected with singleton fibers. Also $p$ is one-to-one over the complement of $\bigcup_m D_m$ by Section 5.

No copy of $X$ in $P$ can lie in a finite union $p^{-1}(\bigcup_{k\le m}D_k)$. To see this use induction on $m$. A copy contained already in the earlier union is excluded by induction. Otherwise a nonempty relatively open part of it lies in $E_m$, since the earlier union is closed. This part contains a copy of $X$ and hence of $C$, contradicting constancy. The argument uses no Baire assumption about $X$.

The zero set of the first angular coordinate of $p\circ i$ separates $X$, so $i(X)$ contains a copy $X_1$ of $X$ lying over $H$. If $p(X_1)$ is a point, it is either on one of the listed levels, which was just excluded, or has singleton fiber, also impossible. Thus some other circle coordinate takes at least two distinct values on $p(X_1)$. Choose two points of the countable dense set that separate these values on the circle, one in each open arc between them. Their combined inverse image in $X_1$ is a separator. It contains a copy of $X$, contained in the inverse image of two listed levels. This contradicts the finite-union assertion and proves the theorem. $\square$

## 8. What remains

Lemma 1 excludes compact connected metric common models by separability in the uniform metric. This step does not extend automatically to a noncompact connected metric space, even a separable one. The two cuts and the replacement lemma show precisely what a surviving example would need. Every nontrivial connected subspace would have to admit, for every binary string, a map hitting both the associated ray and its triod remainder. A conclusion about the whole separable metrizable problem would require a further argument.

Two observations clarify this last obstacle.

1. Even a noncompact, connected, locally connected subspace of more than one point is excluded. In a map meeting both parts of $W$, the closed inverse image of the remainder has a boundary point in it. Every connected neighborhood there maps onto a tail of the ray, impossible by continuity at that point since every tail has diameter bounded below.

2. There actually is a connected separable metrizable common model for all the $W_\alpha$ if compactness is dropped. Let $K=\{0,1\}^{\mathbb N}$ and use the uniform metric on continuous maps from $K$ to $T\times[0,1]$. For each continuous $r:K\to[0,\infty)$ form the section
$$
 \alpha\longmapsto (w_\alpha(r(\alpha)),(1+r(\alpha))^{-1}).
$$
These are continuous since the walk on a bounded time interval depends on only a finite prefix. The sections form a path connected set by linearly interpolating the functions $r$ and using uniform continuity on bounded time intervals. Its closure $E$ is connected and separable metrizable. Evaluation at each $\alpha$ maps $E$ into $W_\alpha$, hitting the entire ray by the constant time functions. For any point of the triod one can choose constant times tending to infinity at which *all* the walks visit that same point, by using the full excursions at even indices on the chosen arm. This supplies the entire remainder as well. Hence the compact counting step really does fail for general connected separable metric domains. The path connected subset prevents $E$ itself from being a candidate.
