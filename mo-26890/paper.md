# Ordered trails through a series-parallel quotient

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial results on [MathOverflow 26890](https://mathoverflow.net/questions/26890). These ordinary mathematical proofs await independent review.*

## 1. The routing problem

Let $G$ be a finite undirected multigraph. Discard loops and count parallel edges separately. Write $d(X)=|\delta(X)|$ for cut size. A graph is $k$-edge-connected when every nonempty proper vertex set has cut size at least $k$. We seek edge-disjoint paths for the consecutive pairs in a word $v_0,\ldots,v_k$. Vertex repetitions are allowed and a pair of equal vertices can use the empty path. When the specified vertices are distinct, concatenation gives exactly the required trail. Conversely one can trim a trail at its specified visits and erase cycles in each leg.

The question asks whether $k$-edge-connectivity suffices. The [MathOverflow discussion](https://mathoverflow.net/questions/26890) records the even case via [Okamura's 1988 theorem](https://www.sciencedirect.com/science/article/pii/0095895688900779), and the cases $k=3,5$. It leaves odd $k\ge7$ open. My main result is the following.

**Theorem 1.** Suppose $G$ is $k$-edge-connected, $k\ge1$, and its vertices are partitioned into parts, each containing $k$ edge-disjoint spanning trees on that part. Singletons are allowed. If the multigraph obtained by contracting the parts has no $K_4$ minor, then every word of $k+1$ vertices has the required routing.

This covers all series-parallel multigraphs, using the convention that series-parallel means no $K_4$ minor. For simple graphs of high connectivity the partition is important. For example take any such multigraph of connectivity at least $k$, replace each vertex by a sufficiently large complete graph and attach the incident edges at distinct vertices. This produces simple examples even when the original edges have high multiplicity. A clique on $2k$ or more vertices has the required trees. One construction pairs $2k$ vertices into $k$ pairs. For the tree of pair $i$ use its internal edge and a perfect matching between it and each other pair, using complementary matchings for the two trees concerned. Extra vertices attach once to each tree at different neighbors. The resulting graph is $k$-edge-connected since a cut either splits a part or projects to a cut.

I also prove a sharpness statement. For **every odd** $k\ge3$, connectivity $k-1$ together with all the individual demand cut inequalities can fail, even on a series-parallel multigraph with all terminals on the outer face. A simple version has distinct terminals. This sharpness statement does not refute the question at connectivity $k$.

The Left to Solve discussion motivated the choice of approach. @LDJAI studied rings and compatible odd cuts, and @brennanmceachran described a general obstruction to deleting two legs while losing only two units of connectivity, using Huck and Okamura's closed-trail examples. The proof below establishes that deletion principle on the entire minor-closed class in Theorem 1 before lifting through the partition.

## 2. Two elementary facts about bonds

A *bond* is a minimal nonempty edge cut, equivalently the cut between two connected shores in a connected graph. To check a lower bound on cut sizes after deleting edges, it suffices to check the edges remaining in each original bond. Every original cut contains a bond, by taking an inclusion-minimal nonempty disconnecting subset of it.

**Lemma 2.** In a graph without a $K_4$ minor a simple cycle meets any bond in at most two edges.

**Proof.** Otherwise the cycle has at least two runs in each shore. Connect two different runs in the first shore by a path in that shore. Between consecutive hits of the cycle choose a segment joining distinct runs. Its interior misses the cycle and both open cycle arcs between its ends meet the other shore. Join points on those arcs in the other shore and again take a segment between consecutive hits going from one arc to the other. Its interior also misses the cycle. These two paths are disjoint since their shores differ. Together with the cycle they subdivide $K_4$. $\square$

A *theta* consists of three internally disjoint paths with the same two distinct ends $u,v$, called hubs. The paths are its arms.

**Lemma 3.** In a graph without a $K_4$ minor no component of $G-\{u,v\}$ can meet the interiors of two different arms of a theta.

**Proof.** A path avoiding the hubs between two such interiors has a segment joining different arms with its interior off the theta. That segment and the theta subdivide $K_4$, with the two hubs and the two ends of the segment as branch vertices. $\square$

## 3. A path through a specified vertex

**Lemma 4.** Suppose $G$ has no $K_4$ minor, is $q$-edge-connected with $q\ge2$ and has no cut vertex. For distinct $s,x,t$ there is a simple $s,t$ path through $x$ whose deletion leaves edge-connectivity at least $q-2$.

**Proof.** Take a cycle through $s,t$ by the vertex version of Menger's theorem. If $x$ is off it, use a two-fan from $x$ to the cycle with distinct ends $u,v$, disjoint from the cycle internally. This follows by adjoining a new vertex adjacent to the whole cycle and applying Menger from $x$ to that vertex. Thus either there is a cycle through the three terminals, or there is a theta with $s,x,t$ in the interiors of three distinct arms. Indeed, if one of the two $u,v$ arcs contains both $s,t$, use that arc and the fan. On a common cycle choose the $s,t$ arc through $x$ and use Lemma 2.

For the theta write the arms as $P_s,P_x,P_t$. Consider the two paths
$$
 s\to u\to x\to v\to t,\qquad
 s\to v\to x\to u\to t,
$$
each following the indicated arms. If a bond meets the arms in $a,b,c$ edges respectively then
$$
 a+b\le2,\quad b+c\le2,\quad c+a\le2
$$
by applying Lemma 2 to all three cycles. The only way to meet more than two theta edges is to meet each arm exactly once. This separates the hubs. Such a bond can cause failure only if its size is exactly $q$ and it hits the chosen path three times.

Orient each possible bad shore to contain $u$ and miss $v$. To obstruct the first path it must miss $s$ and contain $t$. To obstruct the second it must contain $s$ and miss $t$. Suppose both obstructions exist. Call the shore containing $s$ by $S$, and the one containing $t$ by $T$. Put
$$
 A=S\cap T,\qquad B=S\setminus T,\qquad C=T\setminus S,
 \qquad D=V(G)\setminus(S\cup T).
$$
These contain $u,s,t,v$ respectively. Counting gives
$$
 2q=d(S)+d(T)=d(B)+d(C)+2|E(A,D)|.
$$
Thus $d(B)=d(C)=q$ and there is no edge between $A$ and $D$. Both $B$ and $C$ induce connected graphs since otherwise the cuts of their components would sum to at least $2q$. The middle arm $P_x$ from $u$ to $v$ must hit $B$ or $C$. The corresponding connected shore links its interior to the interior of $P_s$ or $P_t$ without using either hub. This contradicts Lemma 3. One of the two paths therefore works on every bond. $\square$

This calculation handles both parities of $q$. For odd $q$ one could instead invoke the compatibility of minimum cuts.

## 4. Gluing and iteration

**Lemma 5.** Without the assumption on cut vertices, and allowing arbitrary repetitions of $s,x,t$, there is a trail routing the two legs $s,x,t$ whose deletion leaves connectivity at least $q-2$.

**Proof.** Induct on the number of vertices. At a cut vertex $w$ split the graph into two proper connected graphs sharing only $w$ and sharing no edges. Each is $q$-edge-connected since a cut extends by placing the other graph on the side of $w$. If the terminals are all on one side use that side. If two occur in one side and a single endpoint occurs in the other, route up to $w$ and continue on the other side. In the case where the sole terminal on one side is the middle vertex $x$, use the two legs $s,w,t$ on the first side and insert the closed excursion $w,x,w$ on the second at the specified visit to $w$. Occurrences of $w$ can be assigned to either side. Single legs are included by repeating an endpoint. Combining residual graphs at a single vertex preserves the common connectivity bound.

In a graph with no cut vertex and at least three vertices, distinct terminals are covered by Lemma 4. For two distinct vertices use a cycle through them, taking one arc for a single leg and the whole cycle for a return trip. Apply Lemma 2. On two vertices use at most two parallel edges, and on one vertex do nothing. $\square$

**Proof of Theorem 1.** First work in the quotient, which inherits $k$-edge-connectivity. Use Lemma 5 on the first two legs, delete their edges and repeat. The residual graph still has no $K_4$ minor. If one leg remains its endpoints are connected. Trim the individual legs to simple paths. In the original graph, for each leg join successive attachment points within each visited part, including the actual terminal at an end. A simple quotient path needs at most one connection in each part. Use the tree numbered by that leg, including for a leg lying entirely within a part. The resulting paths are edge-disjoint. $\square$

## 5. A sharp obstruction one unit below the conjecture

Let $k=2l+1$ with $l\ge1$. Take the cycle in order
$$
 a,\ x,\ b,\ c,\ y,\ d,\ a
$$
with $l$ parallel edges per link. Add just one edge $xy$. Use the word starting with $a,c$ and then append the pair $b,d$ exactly $l$ times. It has $k$ legs. The underlying simple graph is outerplanar.

Every nontrivial cut has size at least $2l$ and the singleton $a$ shows equality. Each cut has capacity at least the number of legs whose ends it separates. Indeed the only possible violation would be a cut of size $2l$ separating all $2l+1$ pairs. Such a cut must separate $a,b$ from $c,d$ and cross exactly two cycle links. Those links must be $bc$ and $da$, forcing $xy$ to cross as well.

Nevertheless no routing exists. The cut of $\{a,d\}$ has size $2l$ and separates every leg except $c,b$. The cut of $\{a,x,b\}$ has size $2l+1$ and separates all legs. Each is saturated. Hence every edge of both cuts must be used, in particular every edge incident to $a$. The used degree of $a$ would be $2l$, impossible at the start of a trail ending at $d$.

For simple graphs and distinct terminals replace the six vertices by large cliques as in Section 1, giving a separate representative to each occurrence in the word. Make each clique large enough that any cut splitting it already has at least $k$ edges. All other cuts project, so connectivity is $k-1$ and the demand inequalities persist. A solution would contract to a trail for the word above after deleting stationary steps. All consecutive letters are different, so contraction preserves the required visits.

Thus merely adding the full set of demand cut inequalities to connectivity $k-1$ fails for every odd $k\ge3$, even for the simple graphs with a series-parallel quotient considered here. This example also shows why testing every cut separately can miss a parity obstruction caused by two of them together.

## 6. What happens without the chord

For comparison, on a cycle with exactly $l$ edges per link the cut inequalities **do** suffice for any word of $2l+1$ legs. Here is a proof that also handles repeated vertices.

Let $s,t$ be the two endpoint vertices. If $s=t$, the supply plus demand graph has even degrees and we apply the [Okamura–Seymour planar multiflow theorem](https://www.sciencedirect.com/science/article/pii/S0095895681800123) in its usual integral form. With all terminals on a common face, integral edge capacities, the cut inequalities and even degrees in the combined graph, it provides the required edge-disjoint paths. Draw parallel copies close together with all vertices on the outer face.

If $s\ne t$ we will remove one copy of a path along one of the two $s,t$ arcs to restore even parity. It suffices to check intervals of cycle vertices. Every other shore is a disjoint union of intervals, with additive supply cut sizes and subadditive demand cut sizes, also after removal.

An interval cut of capacity $2l$ is tight only if exactly one leg, say leg $i$ for $1\le i\le k$, fails to cross. Then $s,t$ lie on the same side and the interval avoiding both contains precisely the following positions of the word, numbered $0$ through $k$:
$$
 \{j<i:j\text{ odd}\}\ \cup\ \{j\ge i:j\text{ even}\}.
$$
Such an interval lies on one open endpoint arc. There cannot be tight intervals on both arcs. Their two sets of positions would have to be disjoint. The displayed formula then forces their exceptional indices to be $1$ and $k$, since otherwise they share position $1$ or $k-1$. All internal even positions would lie on one arc and all internal odd ones on the other. Taking the former open arc together with $s$ separates every leg, contrary to the cut inequalities.

Remove one path along the arc containing no such tight interval. An interval cut tight before removal loses nothing. If its shores separate $s,t$ it loses one edge and had at least one unit of slack. Otherwise the number of crossing legs is even and a nontight interval cut has slack at least two. This proves the cut inequalities after removal. The combined degrees are now even, so Okamura–Seymour applies. When a supply edge has capacity zero it can be omitted. A disconnected supply can be treated componentwise since no demand crosses a zero cut.

## 7. A separate plane graph criterion

There is also a sufficient condition without the minor restriction. Let $k$ be odd and let the connected plane multigraph be $k$-edge-connected. Leave one of the $k$ legs aside and partition the others into pairs. Suppose each pair has its endpoints on a common face and can be drawn as two noncrossing pairings of boundary occurrences there. The face can vary from pair to pair. For shared endpoints one may take consecutive occurrences in the same corner by infinitesimal separation. In particular one can always pair two legs through a common middle terminal if the three vertices are on a face. Under this hypothesis the word can be routed.

To justify this, mark the occurrences by small arcs from their vertices into the corresponding faces, in the desired cyclic order. For a single face and two noncrossing pairs, the corresponding endpoints can be joined by edge-disjoint portions of the facial walk. For two legs sharing a middle vertex, take the portion through that vertex in the appropriate direction. A face boundary uses no edge twice in a bridgeless plane graph. Moreover it meets every bond in at most two edges, since a bond is a simple cycle in the planar dual and incidences at the face correspond to edges of that cycle at a single dual vertex. This standard duality also follows by noting that a primal cut gives even degrees in the dual, and any simple dual cycle gives a cut by separation, so minimality forces a single cycle.

Hence we can peel off these two legs at a cost of at most two units of connectivity. Each future pairing is still drawable in a single face. Indeed its two open disjoint arcs drawn in the original face remain in the complement of the residual graph with the same endpoints. They are still noncrossing in the boundary order of that face, since the residual graph is connected and its faces are disks when boundary occurrences are distinguished. There is no disjointness requirement between drawings for different stages. Immediately before each peel the connectivity is at least three, so the required absence of bridges holds. After all peels it is at least one, as needed for the last leg.

In particular this applies when all terminals are incident to one face. The result also lifts through the spanning-tree partitions of Theorem 1 when the quotient has the indicated plane embedding and the projected pairs admit the indicated boundary routings. Empty legs can use no edges.

## 8. Checks and remaining case

The accompanying **verify.py** enumerates connected simple supports up to five vertices up to isomorphism, excludes $K_4$ minors by testing branch sets, and assigns all multiplicities from one through three along with a deterministic sample of larger multiplicities. On each instance of connectivity $q\ge2$ it explicitly searches the pairs of simple paths and checks every residual cut. It checks 924,414 triples with unequal consecutive terminals across 12,758 instances. The obstruction is checked by cut and parity calculations through $k=201$ and by a separate path enumeration through $k=15$.

The proofs are independent of these computations. The remaining difficulty for general odd connectivity is routing when a cycle can meet a bond many times and the different arms of a theta can be joined away from the hubs. The $K_4$ hypothesis in the proof enters precisely at these two points.
