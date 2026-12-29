# Isolating a component in a packing of mixed branchings

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial solution of Hui Gao's [Conjecture 3](https://arxiv.org/abs/2511.18952). Pending independent review.*

## 1. Results

A mixed graph has individually labeled directed and undirected links. Parallel links are allowed and loops are excluded. A subpartition is a family of pairwise disjoint nonempty sets of vertices, with no requirement to cover. Write $\mu(P)$ for the number of undirected links crossing at least one part, counted once, plus the sum of the numbers of directed links entering the individual parts. Write $p=|P|$.

Let $n\ge2$, $k\ge0$, $d\ge1$ be integers, put $q=k+1$, and assume
$$
  \mu(P)>(q-1/d)(p-1) \qquad(p\ge2). \tag{1}
$$
Gao asks for disjoint mixed spanning arborescences $T_1,\ldots,T_k$ and a further disjoint mixed branching $F$ with more than $(1-1/d)(n-1)$ links, such that either $F$ is spanning and connected or some component of $F$ has at least $d$ links. All branching orientations are outwards from their roots. Isolated vertices count as components. Set $c=\lceil(n-1)/d\rceil$. The strict size requirement is precisely that $F$ have at most $c$ components.

**Theorem 1.** The conclusion holds in each of the following parameter ranges.

* $d=2$, with arbitrary $k,n$.
* $n=d+2$ and $n\le 2k+3$.
* $n=(c-1)d+2$ and $k=1$, with arbitrary $c,d$.
* $d=3$ and $3\mid n$, with arbitrary $k$.

We give more general statements in terms of a critical subpartition. In the nontrivial case one exists, as recalled below. Choose $P$ with
$$
 \mu(P)=qp-k-c \tag{2}
$$
minimizing $p$, and then maximizing the size of the support (the union of its parts). Write $O$ for the omitted vertices.

**Theorem 2.** The conclusion holds if

1. $p=n$ and either $k=1$ or both $c=2$ and the minimum degree is at most $2k$, or
2. $n=cd$ and there is no undirected link inside $O$.

In the first case we prove the stronger assertion that an extra branching with an isolated vertex can be used. We also give a test using prescribed paths of length at most one into that vertex, for arbitrary $k,c$. The construction for $c=2$ permits fewer than $k$ in-capable links at the chosen vertex.

The general conjecture remains open here. In particular a proof for one spanning tree with arbitrary $O$ does not follow from the first case.

### Background and credit

The reduction to (2), including the size bound and the method of marked subpartitions, is due to Cameron-Lyons in the [Left to Solve discussion](https://lefttosolve.com/p/arxiv-2511.18952) (notes 2958181, 2958182, 2958304, 2961024 and reduction R3). Section 2 includes a derivation to make the dependencies explicit. The idea of splitting a low degree vertex and lifting a packing is due to Harry-Jing (3105328). MattGaiser (3204238) gave the exchange for ordinary pairs and the one-tree star argument with two components. We extend the splitting argument to vertices with missing incoming arcs by reserving rows of roots, and extend the one-tree argument to arbitrary component counts by optimizing reachability from the source. Section 5 develops a different extension of Gao's argument in the directed case.

## 2. Cut conditions and the size reduction

For a digraph use $\rho(X)$ for the incoming cut size. We use [Edmonds' disjoint branchings theorem](https://www.lamsade.dauphine.fr/~cornaz/Enseignement/M2_MODO/DATA/B5.PDF) (Section 42.6c). For prescribed nonempty root sets $S_i$, disjoint spanning branchings with these root sets exist precisely when every nonempty $X$ has $\rho(X)$ at least the number of sets $S_i$ missing $X$.

For a mixed graph, the corresponding criterion is
$$
 \mu(Q)\ge \sum_{X\in Q}\#\{i:S_i\cap X=\varnothing\}. \tag{3}
$$
Indeed, necessity follows by counting. To orient an edge $uv$ one direction can fail only on a tight row covering its tail and omitting its head. If both fail, pool the two tight rows and replace properly intersecting parts by their union and intersection until laminar. The sum of squared sizes increases at each step. The right side cannot decrease. Peel away the maximal parts, taking one copy of each, as the first row. The remaining parts form a second row, since vertex multiplicities are at most two. The two supports are the union and intersection of the old supports. For each row, $\mu$ is the sum of the directed in-cuts of the parts plus half the sum of their undirected cuts and the undirected cut of the support, with the factor one half applying to all the undirected terms. Part terms cannot increase by submodularity. The two support cuts strictly decrease in total because of $uv$. This contradicts (3). Orient successively, then apply the directed theorem.

If $Z$ is fixed as the root set of $F$ and tree roots are free, the criterion becomes
$$
 \mu(Q)\ge k(|Q|-1)+\#\{X\in Q:X\cap Z=\varnothing\} \qquad(Q\ne\varnothing). \tag{4}
$$
To see sufficiency, start with $k$ free tree roots. The lower demand for the number placed on the support of a nonempty row is $q|Q|-\mu(Q)-\#\{X\in Q:X\cap Z\ne\varnothing\}$. Its maximum for each fixed support, given value zero at the empty support, is supermodular by the preceding uncrossing. It is at most $k$ and is $k$ at the whole vertex set. An integer allocation meeting the demands exists. Indeed subtract the numbers already placed from the demands. The sets attaining the positive maximum are closed under intersection, so place one unit at a vertex in their intersection. This reduces the maximum by one. Now use (3).

For completeness mark any selection of $f$ parts of a nonempty row $Q$ and write
$$
 b=k(|Q|-1)+f-\mu(Q).
$$
The minimum number of extra roots is the maximum total $b$ of lists of rows whose marked parts are all disjoint. Necessity follows from (4). For the converse let $L_t(U)$ denote the maximum with marked parts avoiding $U$ and marked load at each vertex at most $t$. Discard nonpositive rows. Each surviving row marks at least one vertex by (1) and nonnegativity at one part. Thus a maximum exists.

We have $L_t(U)=tL_1(U)$ for positive integral $t$. For the upper bound uncross all parts in an optimal list, keeping both marks, neither, or just the intersection when only one part was marked. Marked loads never increase. Peel maximal parts successively. The number of layers is at most the original row count. At level $j$ the support consists of vertices of multiplicity at least $j$. Thus each undirected edge contributes the absolute difference of endpoint multiplicities to the sum of support cuts, at most its original contribution. Total $b$ cannot decrease. Move marks down from any marked ancestor to any unmarked descendant, ordering identical copies by layer, until impossible. This increases the sum of marked depths and maintains the load bounds. At each vertex the marked layers are now a consecutive interval. Splitting the layers by their index modulo $t$ gives the upper bound. Repetition gives the reverse bound.

If $L_1(U)>0$, some vertex outside $U$ reduces it when added. Otherwise pool one optimal list missing each vertex to get $nL_1(U)\le L_{n-1}(U)$, impossible. Starting with $U$ empty and adding such vertices until zero yields (4) with $Z=U$ by marking every missed part. The one-part row on the whole graph ensures nonemptiness.

In a positive row with $s$ parts,
$$
 db+(d-1)(s-1)\le df, \tag{5}
$$
strictly for $s\ge2$. In a layered list with disjoint marks each positive row except the last has an unmarked part containing a later mark. Thus $\sum(s-1)\ge\sum f-1$, giving $d\sum b<n+d-1$ by (5), also when all positive rows have one part. Consequently at most $c$ extra roots suffice. If $d=1$ the size bound alone suffices. If $c=1$, or fewer than $c$ roots suffice, or $n>cd$, connectedness or averaging finishes the proof.

In the remaining case $d,c\ge2$, $n\le cd$, and an optimal list has $\sum b=c$. By (5), $\sum(s-1)\le\sum f-1$ (strictness before integer rounding if any row has at least two parts). Pool the marked parts alone. Their crossing count is at most the sum for the old rows, so the fully marked new row has demand at least $c$, hence exactly $c$. This gives (2). In particular
$$
 p\ge d(c-1)+2,\qquad |O|\le n-p\le d-2. \tag{6}
$$
Every nonempty row of size $s$ has $\mu\ge qs-k-c$, strictly for $s<p$. For $k=0$ merging two parts or dropping a part would have to lose zero links, by this strictness. This contradicts $\mu(P)=p-c>0$. Hence $k\ge1$.

At equality (2) every counted link is used and enters a part. All tree roots are inside parts and all $c$ extra roots belong to distinct parts. Each tree and $F$ restrict to a connected spanning tree on every part, since the number of incoming links plus internal roots there is exactly one for each color. In particular contracting the parts preserves the packing. All links between $O$ and a part that are undirected must point towards the part.

## 3. A star with some paired links and some unrestricted bundles

First suppose $p=n$. There are $m=qn-k-c$ links. Write $i(X)$ for the internal link count and $\rho_0$ for the in-cut using just the original arcs. Put
$$
 a(X)=q(|X|-1)-i(X),\qquad b(X)=q|X|-i(X)-\rho_0(X).
$$
Merging $X$ in $P$ gives $a(X)\ge1$ for $|X|\ge2$, and $a(X)=0$ on singletons. Dropping $X$ gives $b(X)\ge1$ on nonempty proper sets, and $b(V)=k+c$. The function $a$ is intersecting submodular and $b$ is submodular with $b(\varnothing)=0$. Indeed $i+\rho_0$ is the sum of original arc indegrees on $X$ plus the internal undirected count.

Any multiset $R_0$ of root occurrences with $R_0(X)\le b(X)$ for all $X$ extends to a multiset $R$ of size $k+c$ satisfying the same bounds. Add a unit outside the union of all tight sets until $V$ is tight, using closure of tight sets under union. There is then an orientation with indegrees $q-R(v)$. Match each undirected edge to a head slot at one endpoint after deducting original indegrees. The inequalities for $b$ are exactly the capacity conditions of Hall's theorem and the total is exact. Thus
$$
 \rho(X)=q+a(X)-R(X) \qquad(X\ne\varnothing). \tag{7}
$$

Here is the combinatorial assignment we will use. At a vertex $z$ give each incoming arc $x\to z$ a separate row with initial token $x$. Insert empty rows to make $k$ rows. Each outgoing arc $z\to y$ supplies a token $y$ to be placed in a row. A row is either **ordinary**, with one initial token and space for at most one outgoing token, or **unrestricted**, with arbitrarily many places. Empty initial rows are always unrestricted. Tokens are labeled by their arcs.

**Lemma 3.** Suppose for every nonempty $X\subseteq V-z$ that the number of initial and outgoing tokens lying in $X$ is at most $k+f(X)$, where $f$ is nonnegative, integer valued and intersecting submodular, zero on singletons. Suppose there are at least as many outgoing tokens as empty initial rows. In either of the following cases all tokens can be placed with every row nonempty.

* All rows are unrestricted.
* There are at most $2k$ tokens altogether.

In both cases we can arrange
$$
 D(X):=\sum_i (|S_i\cap X|-1)_+\le f(X), \tag{8}
$$
where $S_i$ is the multiset in row $i$. The singleton bounds make these actual sets.

**Proof.** Give one outgoing token to each empty row. In the second case treat every row as ordinary from now on, with its one token fixed. Maximize the number placed subject to (8) and the row capacities. Suppose $y$ remains. Tight sets in (8) merge on intersection, because $D$ is supermodular. Take the maximal tight set $B$ containing $y$, which exists by the singleton condition. Each row with space meets $B$, since otherwise it could accept $y$. If every row meets $B$, the placed tokens there already number $k+f(B)$, a contradiction. This proves the first case.

In the second case some row with space exists by the total count. Its fixed token $v$ is in $B$. Some full pair $x,u$ misses $B$, with $u$ movable. Replace this pair and the singleton $v$ by the pairs $x,y$ and $v,u$. Neither new pair is contained in a previously tight set, since such a set would merge with $B$. A set containing both new pairs loses the old pair. Hence (8) persists, a contradiction. $\square$

A caution about extending this argument past $2k$. With $k=2$, let one unrestricted row start with $x$ and an ordinary row with $u$. Give them outgoing tokens $x,v,v$ with three distinct labels $x,u,v$ for the vertices. The unrestricted row cannot take $x$ or two copies of $v$. There is no assignment, even for $f(X)=3(|X|-1)$, which satisfies the token bounds. This is a local obstruction to the proposed exchange, not a counterexample to Gao's conjecture.

### Two components

Let $c=2$ and choose $z$ of degree at most $2k$. Prescribe one root at $z$ and extend and orient as in (7). Then $z$ has $j\le k$ incoming arcs and $h=k-j$ empty initial rows. Also $\deg(z)\ge q$ by $a(V-z)\ge1$ and $m=q(n-1)-1$. There are at least $h$ outgoing tokens. Use ordinary rows for the $j$ incoming arcs, and unrestricted rows for the others. The token bound of Lemma 3 with $f=a$ follows from
$$
 \#\{\text{tokens in } X\}=q+a(X)-a(X+z)\le k+a(X), \tag{9}
$$
where $X+z=X\cup\{z\}$.

Delete $z$. Replace each ordinary pair $x,y$ with a marked arc $x\to y$. Leave ordinary singletons unused for now. For each originally empty row use $S_i$ as a prescribed root set. The remaining $q-h$ root sets are singletons taken from $R$ outside $z$, since $R(z)=h+1$. In this auxiliary digraph, the indegree at every vertex is $q$ less the total root multiplicity there. Indeed replacing a pair restores the contribution of its outgoing token, and all remaining outgoing tokens become roots. Thus Edmonds' criterion reduces for each nonempty $X$ to
$$
 \#\{\text{marked pairs in }X\}
  +\sum_{\text{originally empty }i}(|S_i\cap X|-1)_+\le a(X).
$$
This is (8). Among the $q-h=j+1$ singleton-root trees at least one avoids the at most $j$ marked arcs. Use it as $F$ with $z$ isolated.

To lift, any originally empty row gives a tree rooted at $z$ by connecting $z$ to all its roots. For each row containing marked arcs remove them. Their heads become roots of the detached pieces. Choose one marked arc whose tail is in the original root piece, for example the first along a root path to a marked head. Attach $z$ by its incoming link from that tail and connect $z$ to all marked heads by the corresponding outgoing links. This applies also to an originally empty row with marks, with the following convention. For such a row, $z$ itself is the root, and one simply connects it to every old root and every detached head, using no incoming link. If $s$ singleton-root trees use marks, there are exactly $j-s$ unused incoming links, one to attach $z$ as a leaf in each remaining singleton-root tree other than $F$. All links are distinct. Since $n-1>(c-1)d$, one component of $F$ has more than $d$ vertices.

## 4. One spanning tree, with arbitrary component count

The following sufficient condition applies to any $k$. Suppose we have an orientation as in (7), a vertex $z$ with $j\le k$ incoming arcs, and a root multiset $T$ consisting of their $j$ tails and $k-j$ copies of $z$. Assume
$$
 R=T+\mathbf1_Z,\qquad z\in Z,\qquad
 \rho(X)\ge k-T(X)\quad(\varnothing\ne X\subseteq V). \tag{10}
$$
Then $z$ can be isolated. To see this, take all rows unrestricted and put
$$
 f(X)=a(X)-(|Z\cap X|-1)_+,\qquad \varnothing\ne X\subseteq V-z.
$$
This function has the properties in Lemma 3 by (7) and (10). The token bound follows from (9) since $a(X+z)\ge\max(1,|Z\cap X|)$, again by (7) and (10). The outgoing token count is at least $k-j$ by applying (10) to $V-z$. After deleting $z$, prescribe the $k$ root sets from the lemma and $Z-z$ as the extra root set. The indegrees are again $q$ minus root multiplicities. The cut test is (8) by the definition of $f$. Attach all outgoing tokens from $z$, using the designated incoming link for each row with an initial token. This proves the claim.

For $k=1$ we always obtain (10). Replace each undirected link temporarily by both arcs and consider the strong components. There is just one source component $S$, since two would contradict (1). No undirected edge leaves $S$ and no original arc enters it.

If some $z\in S$ is in no set with $b=1$, prescribe two root occurrences there. Otherwise take a maximal $B$ with $b(B)=1$ meeting $S$. Such a $B$ cannot contain $S$, since $b(S)=2+a(S)\ge2$ and $b(B)=b(S)+b(B-S)$ if $S\subseteq B$. Distinct maximal sets of value one are disjoint by submodularity. Also if $B$ meets $S$ it is contained in $S$, by the same additivity between subsets of $S$ and its exterior. There is a true arc $x\to z$ entering $B$ from $S-B$ since $\rho_0(B)=2+a(B)-1\ge1$. Prescribe one occurrence each at $x,z$, feasible since no set of value one contains both. In the first case put $x=z$.

Extend and orient, subject to those prescriptions, maximizing the number reachable from $x$. This includes $z$. If the reachable set is proper, some undirected edge crosses it, directed inwards, since all vertices were reachable in the bidirected version. Its exterior endpoint can be reached along oriented undirected edges from a positive deficit outside. Indeed, for the set $Y$ of exterior vertices not so reached, no oriented undirected link enters $Y$ and the deficit on $Y$ is zero, contradicting $b(Y)\ge1$ if nonempty. Reverse the resulting path through the crossing edge. This moves a unit of deficit from outside to inside while preserving every old path internal to the reachable set, a contradiction.

Thus all vertices except possibly $x$ have deficit at most one. The deficit at $x$ is at most two. Subtracting the one tree root at $x$ leaves the indicator of a set $Z$ containing $z$. If $x\ne z$, the prescribed true arc is the unique incoming link at $z$. If $x=z$, none enters. Reachability gives (10), proving the first assertion of Theorem 2.

## 5. When all components would have to be equal

Assume $n=cd$ and $O$ induces no undirected link. If no packing succeeds, every packing with $c$ extra roots has all components of $F$ of order exactly $d$. We will change this conclusion by moving a single vertex of a contracted graph. We must first arrange the roots.

### 5.1 Moving tree roots among parts

Call the parts of $P$ blocks. Fix the $c$ blocks $Z$ occupied by the roots of $F$ in a size-optimal packing. For a subfamily $B$ of blocks let
$$
 L(B)=\max_Q \{q|Q|-\mu(Q)\},
$$
where each part of $Q$ must lie in a block of $B$ and the empty row is allowed. This function is supermodular by uncrossing two maximizing rows. The upper layer lies in the union of the block families, and the lower layer lies in their intersection. If $T$ is a multiset of $k$ blocks proposed for the tree roots, we claim that the exact criterion is
$$
 T(B)+|Z\cap B|\ge L(B)\qquad(B\subseteq P). \tag{11}
$$
Necessity follows by counting on the indicated refinements. For sufficiency we first assign all $k+c$ occurrences to vertices inside their respective blocks. For $Y$ in the support of $P$ (that is, $Y\subseteq\bigcup P$), let $l(Y)$ be the analogous maximum over refinements supported inside $Y$. This too is supermodular. We can assign the occurrences so that their combined multiplicity $R$ satisfies $R(Y)\ge l(Y)$ for all $Y$.

Here are details of the last assertion. For each unassigned unit allow all vertices in its block. The number of units whose allowed sets meet $Y$ dominates $l(Y)$, by (11) on the blocks met by $Y$. Shrink a nonsingleton allowed set by one element while preserving these inequalities. If removal of $v$ fails, there is a tight $Y_v$ meeting that allowed set just in $v$. If this happens for every $v$ in the set, take two distinct such elements. Coverage is submodular and its submodular inequality on those two tight sets is strict, since this particular unit meets both but misses the intersection. This contradicts supermodularity of $l$. Iteration gives the assignment. Label the designated extra occurrence in each block of $Z$ as an extra root, and the rest as tree roots.

It remains to realize the assignment. Require (3) first only on rows refining the blocks. This holds by $R\ge l$ since no one block contains two extra roots. Orient the undirected edges within and between blocks one by one preserving just these rows. The same proof as for (3) works because intersecting parts of refinements are within the same block and remain there after uncrossing. An undirected edge to $O$ can always be oriented towards the block since the other endpoint belongs to no allowed part. This orients every edge since none is internal to $O$.

Now each block has exactly $q$ entrances and root occurrences together, by (2) and the singleton-row conditions on whole blocks. Inside it use the heads of those entrances and the assigned vertices as roots of $q$ separate spanning trees. This is possible by Edmonds on single subsets within the block. Contract the blocks and keep the vertices of $O$. For any vertex subset of this digraph, its incoming cut plus the number of root occurrences there is independent of this construction. Indeed each block has indegree equal to $q$ minus its root multiplicity, arcs into $O$ stayed fixed, and the total internal link count of the subset stayed fixed. Hence the original packing gives all the required Edmonds inequalities on the contracted graph for the new assignment. The lower bound for cut plus root multiplicity is $q+(|X\cap Z|-1)_+$ on a nonempty set $X$, depending only on $Z$. Lift a new packing by matching incoming links to their designated internal trees and root occurrences to the corresponding colors. This proves (11).

If a tree root can be placed outside $Z$, do so. Otherwise fix a feasible $T$ and take the smallest family $B$ tight in (11) containing all its occurrences. This exists since $P$ is tight and tight families are closed under intersections and unions. Every block of $B$ can receive a tree root. Indeed the union, over occupied blocks, of the smallest tight families containing them equals $B$. One root can move to any block of its smallest tight family since no tight constraint loses a unit. Thus $B\subseteq Z$. Put $t=|B|$. A row attaining $L(B)=k+t$ has at most $t+n-p\le t+d-2$ parts. If $t\ge2$, a single part cannot suffice and (1) forces at least $d(t-1)+2$ parts, impossible. Hence $t=1$. All tree roots and one extra root then occupy the same block $z$.

### 5.2 The directed graph after contraction

Take the packing just obtained and contract the blocks, keeping $O$ as individual vertices. Delete loops. Use its orientation on every undirected link crossing $P$. These are all the undirected links remaining, by hypothesis. Keep all arcs, even unused ones. Call the digraph $D$. Use $T$ also for the multiset of tree roots on its vertices, and put $R=T+\mathbf1_Z$.

The tight count in Section 2 implies that $D$ has indegree $q-R(v)$ at every block $v$. For nonempty $Y$ put
$$
 a_D(Y)=\rho_D(Y)+R(Y)-q.
$$
The packing gives $a_D(Y)\ge (|Y\cap Z|-1)_+$. There is also strict slack
$$
 a_D(Y)\ge1\quad\text{when $Y$ contains a block and } |Y|\ge2. \tag{12}
$$
Indeed replace the $s\ge1$ blocks there by a single part also including $Y\cap O$. In the new mixed row the change of crossing count is $\rho_D(Y)-qs+R(Y)$. Every undirected link to the newly covered vertices from a block outside $Y$ points to that outside block and is already counted there. The other crossing links agree with the directed count as well. If $s\ge2$ use minimality of $p$. If $s=1$ use maximality of the support at that $p$. This gives (12).

Every new packing using these $c$ extra roots in distinct blocks, or any other $c$ extra roots in distinct blocks with the same combined block multiplicities and no roots in $O$, lifts. In fact all block entrances must be used. At each block save from the old packing its $q$ internal spanning trees with their entry labels, one for each link entering the block, and the others free of an entry label. Attach each to the new color using that link, distributing the free trees bijectively among the remaining colors. This does not change component membership outside the blocks. Thus in $D$ use weights equal to original block sizes and weight one on $O$.

If all tree roots and an extra root occupy $z$, isolate $z$ in the contracted graph. No link enters $z$. For $X\ne\varnothing$ off $z$, assign tokens from the outgoing arcs of $z$ to $k$ unrestricted rows, taking $f(X)=a_D(X)-(|X\cap Z|-1)_+$. This function is nonnegative and intersecting submodular. At a singleton of $O$ it need not vanish. We detail a small adjustment. Allow repeated tokens within a row, treating their locations as a set in the final root prescription. The proof of the unrestricted case of Lemma 3 still holds. If an unplaced token is in no tight set it can be placed immediately. Otherwise the same maximal tight set argument applies. There are at least $k$ tokens since the trees span. The token bound is a consequence of
$$
 \#\{z\to X\} = q+a_D(X)-a_D(X+z)
 \le k+f(X)
$$
by (12) and $a_D(X+z)\ge|Z\cap X|$. After deleting $z$, the cut requirements for the $k$ root sets and $Z-z$ follow from (8). Explicitly the residual indegree cut is $\rho_D(X)-\#\{z\to X\}$, and the number of tree rows hit is the token count in $X$ minus $D(X)$, even with repetitions. Attach one arc per distinct root of each row to lift. This isolates a block of weight at most $1+n-p\le d-1$, as desired.

### 5.3 A transfer between unequal root locations

There remains a tree root $w\notin Z$. Let $C$ be its component in $F$, $r$ the root there and $U=V(D)-C$. Thus $w,r$ are distinct blocks. Retain the extra forest on $U$ and let $H=D-F[U]$ delete just those links. For every nonempty $X$,
$$
 \rho_H(X)\ge B(X):= k-T(X)+\mathbf1_{X\cap C\ne\varnothing}-\mathbf1_{r\in X}. \tag{13}
$$
This counts the trees and the restriction of $F$ to $C$. Equality implies each tree is connected on $X$ and the extra tree is connected on the intersection with $C$ if nonempty. Tight sets whose intersection meets $C$ merge and intersect to tight sets by submodularity of the cut and equality of the indicator sums there.

There is an arc from $U$ into $C$, by (12) applied to $C$ and $R(C)\le k+1$. Consider such an arc $u\to v$. For $t\in\{r,w\}$ distinct from $v$, try in $H-(u\to v)$ the tree roots $T+\mathbf1_r-\mathbf1_t$ and extra root set $U\cup\{v,t\}$. Relative to (13), before the arc deletion the new demand falls by one on sets meeting both $C$ and $U\cup\{v\}$ but missing $t$, and stays the same elsewhere. Thus the only possible obstruction is a tight set in (13) containing $v,t$ and missing $u$. The case $t=v$ can also be classified as blocked if $\{v\}$ is tight. Even without singleton tightness, if the other choice is blocked the blocking set already contains $v$.

Consequently, if neither choice works there is a tight set containing $v,r,w$ and missing $u$, by union of the obstructions where necessary. Suppose this happens on every such arc. Take the intersection $X$ of all tight sets containing $r,w$. It is tight. If some tree were disconnected on $X\cap C$, connectedness on $X$ would give an arc of this tree from $X\cap U$ into $X\cap C$ (some component lacks the root of the restriction to $X$). The blocking set for that arc excludes its tail, contradicting the definition of $X$. Thus every tree and the extra tree are connected on $Y=X\cap C$. Furthermore there is no unused arc entering $Y$ from outside $X$ by tightness. An unused arc into $Y$ from $X\cap U$ is likewise excluded by the blocking-set argument. As $H$ retains all arcs entering $Y$, this gives $a_D(Y)=0$, contrary to (12) since $Y$ contains $r,w$.

A successful choice therefore exists by Edmonds' theorem. Restore $F[U]$ and $u\to v$ to the new extra forest. These links join distinct rooted pieces in the prescribed direction. Its component at $t$ is contained in $C-v$, of weight strictly less than $d$. There are still $c$ components and total weight $cd$, forcing some component above $d$. This proves Theorem 2.

Finally (6) forces $p=n$ at $n=(c-1)d+2$. For $n=d+2$ in the nontrivial case $c=2$, the sum of degrees is $2q(n-1)-2<(2k+1)n$ when $n\le 2k+3$. At $d=2$ a remaining nontrivial case must have $n=2c$, and for $d=3$, $3\mid n$ it has $n=3c$. In both cases $|O|\le1$. This proves Theorem 1.

## 6. Reproducible checks and limitations

The accompanying Python file enumerates labeled-vertex graphs with multiplicities, identifying permutations of identical links. For $(n,k,d)=(4,1,2),(5,1,3),(4,2,2)$ it tests the critical edge count, parallel multiplicity at most $k$, minimum degree at least $k+1$ and true indegree at most $k$. These filters are necessary here by (6), the bounds on $a,b$, and $c=2$. After (1) the counts are 534, 41,160 and 69,030. The code enumerates candidate forests, tests possible orientations and checks the remaining tree cut inequalities. It also tests isolation of every vertex of degree at most $2k$ in these cases.

In a separate deterministic sample of 200 six-vertex graphs, including nontrivial blocks and omitted vertices, the code enumerates feasible root locations using (3) and compares their projections with (11) for each feasible choice of extra root blocks. All 2,163 comparisons agree. The enumeration checks finite implications and uses the cut theorem. It does not formalize the proof.

The outstanding cases include the problem of replacing the unrestricted-row argument when only some rows can accept multiple outgoing tokens, and treating internal undirected links of the omitted set in the equal-size argument. Even after orienting them for one packing, (12) may lose slack because counted mixed edges can point out of a proposed union.
