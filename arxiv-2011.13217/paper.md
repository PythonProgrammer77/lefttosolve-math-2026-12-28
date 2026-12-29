# The giant-component boundary for biased Maker–Breaker games on random hypergraphs

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Research manuscript, pending independent review. This resolves an infinite family in Larcher's Conjecture 5.1 and classifies when the giant-component constant works. The rest of the conjecture remains open.*

## 1. Results

Let $H$ have $n$ vertices, with each $s$-set present independently with probability
$$
 p=\lambda (s-2)!\, n^{1-s}.
$$
Write $W$ for a Maker win under optimal play. Maker moves first and takes $m$ vertices per turn, Breaker takes $b$, vertices cannot be reused, and a player takes all that remain if short. Maker needs an entire edge. Throughout,
$$
 1\le m\le b,\qquad s\ge m+2
$$
are fixed integers. This is the semi-sharp regime of Larcher [1]. The normalisation puts the emergence of the giant component at $\lambda=1$. With high probability (whp) means with probability tending to one.

**Theorem 1.** The threshold in [1, Conjecture 5.1] is at $C=(s-2)!$ exactly for
$$
                  s=m+2,\qquad m\le b<2m.                    \tag{1}
$$
Specifically, for all the parameters under consideration, Breaker wins whp at each fixed $0\le\lambda<1$. In (1), Maker wins whp at each fixed $\lambda>1$. Outside (1), Breaker wins whp even at some fixed $\lambda>1$.

There is a distinction inside (1) that the leading constant conceals. Define
$$
     \alpha=\log_2\frac{m}{2m-b}.
$$

**Theorem 2.** Suppose (1) holds.

* For $b=m$, Breaker wins whp at $\lambda=1-\varepsilon$ and Maker wins whp at $\lambda=1+\varepsilon$ whenever $\varepsilon\to0$ and $n\varepsilon^3\to\infty$.
* For $m<b<2m$ there are constants $0<c_-<c_+<\infty$, depending only on the game parameters, such that at
$$
    \lambda=1+c\, n^{-1/(3+\alpha)}
$$
Breaker wins whp for $c=c_-$ and Maker wins whp for $c=c_+$.

By monotonicity both conclusions extend outwards. In particular, for $m=2,b=3,s=4$, the displacement of the median above $1$ has order $n^{-1/4}$. These bounds on location do not identify the width of the transition around that median.

**Idea.** The barely supercritical incidence graph has order $n\varepsilon^3$ branch nodes joined by chains typically of length of order $1/\varepsilon$. Maker can acquire a constant fraction as many short paths between her vertices as there are branch nodes. Bisection converts $m$ paths to $2m$ half paths before Breaker responds. Conversely Breaker can start by conceding both endpoints of every long chain for purposes of defence. The weight $d^{-\alpha}$ of a chain of length $d$ is calibrated so that deleting the heaviest chains absorbs the total increase in weight. A truncation argument handles unequal splits and several moves in the same chain. Crucially, short chains can be taken out of this accounting, even for $\alpha>1$.

## 2. Static defence and the strict gap outside (1)

The incidence graph has a left node for each vertex and a right node for each hyperedge, with adjacency denoting membership. An edge of the hypergraph will always mean the entire set of $s$ vertices, including any lying off a specified incidence path.

Put $q=\lfloor b/m\rfloor$ and $d=s-m-1$. Suppose each right node can designate $m+1$ of its neighbours, with each left node designated at most $q$ times. Breaker hits each still unblocked edge as soon as Maker takes a designated vertex. At most $qm\le b$ replies are necessary. Each such edge has a free vertex since its designated set had been untouched and has size $m+1$. If replies coincide this only helps. Extra moves can be made arbitrarily. Equivalently one may play with passes for Breaker and simulate a passed move by an extra claim, skipping a later planned claim if already made.

For $q=1$, it is enough that the incidence graph be a pseudoforest (at most one cycle per component). Orient away from a root in a tree, and around the cycle and then outwards in a unicyclic component. Each right node can use $s-1$ outgoing neighbours, and no left node is used twice. This is Larcher's defence [1, Lemma 4.2]. The argument also applies to any subfamily of full edges.

Here and below we use the following elementary subcritical estimate. For $\lambda\le 1-u$, $0<u<1$, the probability of a component with two cycles is $O_s(1/(nu^3))$. Indeed a connected graph with more than one cycle contains a subdivision of two loops sharing one node, two cycles joined by a path, or three paths with common ends. This follows by taking a spanning tree plus two other edges and pruning leaves. In any such incidence pattern with $l$ left and $r$ right nodes there are $l+r+1$ incidences. A right node with $j$ required incidences contributes at most
$$
       p\,n^{s-j}/(s-j)! = \lambda n^{1-j}(s-2)!/(s-j)!
$$
choices in expectation, taken as zero if $j>s$. Count distinct edges throughout. All but at most two right nodes have $j=2$. Including the choices of left labels gives $O_s(\lambda^r/n)$. The number of patterns for each $r$ is $O((r+1)^2)$, by the at most three path lengths and the sides of the branch nodes. Summation proves the estimate.

For completeness we prove the fixed gap in Theorem 1. The static condition is $(m+1,q)$-orientability in the terminology of Lelarge [2]. The following direct argument avoids evaluating the general threshold formula. Failure implies a set $F$ of right nodes and a set $U$ of left nodes with
$$
            e(F,U)> d|F|+q|U|.                               \tag{2}
$$
Indeed send $m+1$ units from the source to each right node, use unit incidence capacities, and capacity $q$ from each left node to the sink. A deficient cut with $F,U$ on the source side has exactly (2). Delete nodes of internal degree at most $d$ on the right or $q$ on the left until none remain, preserving strict inequality. What remains is nonempty, has minimum degree two and is contained in the ordinary graph 2-core of the incidence graph.

Outside (1), $d\ge2$ or $q\ge2$. Write $l=|U|$, $r=|F|$, $h=e(F,U)$. Then $h\ge 2l,2r$ and either $h\ge3l$ or $h\ge3r$. Thus $h\ge 6(l+r)/5$. Whp there is no such configuration with $t=l+r\le\eta n$, for a sufficiently small fixed $\eta>0$ and $\lambda\le2$. To see this, condition on at most $Bn$ edges for a sufficiently large fixed $B$, an event of probability $1-o(1)$. Give these edges labels and use independent uniform $s$-sets conditioned to be distinct. This conditioning costs a bounded factor since $s\ge3$. There are at most $(C n/t)^t$ choices of the two sets of nodes. For any such choice the probability of $h\ge6t/5$ is at most $2^{st}(t/n)^{6t/5}$ by specifying incidences in the ordered samples. Summing $(C'(t/n)^{1/5})^t$ gives $o(1)$, by a geometric tail and convergence at each fixed $t$.

At $\lambda=1$ the proportion of nodes in the incidence 2-core is whp arbitrarily small. The same bound with the specific tolerance $\eta$ holds for $\lambda$ slightly above one. Here are details. A core node admits a nonbacktracking walk of any fixed length $L$. The exploration to fixed depth from a left node converges to a tree with independent Poisson$(\lambda/(s-1))$ forward right children at each left node and $s-1$ forward left children at each right node. From a present right root start with $s$ left children. This follows by exposing incident sets with fresh vertices, whose counts have the indicated binomial-to-Poisson limits. After truncating at any fixed exploration size, collisions cost $O(1/n)$, and the truncation can be removed by the bounded expectation at fixed depth. The same argument at two distinct roots gives independent limits, conditioning on their presence for right roots. Summing indicators, the diagonal terms have order $O(n)$ and the off-diagonal covariances sum to $o(n^2)$, also for right roots after multiplying by $p^2$. At one, the two-generation left branching process is critical and nonconstant and dies out almost surely. Take $L$ large and then increase $\lambda$ slightly by continuity of these finite-depth probabilities. Whp fewer than $\eta n$ nodes admit such walks, ruling out (2). This proves the claimed strict gap.

## 3. A game on chains

Assume (1) for the remainder. A loose path of length $D$ has consecutive joints $x_0,\ldots,x_D$, each edge consisting of $x_{i-1},x_i$ and $m$ other vertices private to it within the path. Paths used together by Maker will have disjoint vertex sets, or may share endpoints already claimed by Maker. In the defensive argument the endpoints are formally conceded and need not be distinct.

**Lemma 3 (attack).** Suppose Maker is to move and has $P$ paths of length at most $D$ with both endpoints hers, all other vertices free and disjoint as above. She wins if $P\ge m$ for $b=m$, and if $P\ge C_m D^\alpha$ for $b>m$, with a sufficiently large constant depending only on $m$.

A path of length one wins immediately. Otherwise choose $m$ paths and claim one middle joint in each. The $2m$ new paths have disjoint free vertices. Work through one generation while at least $m$ unused paths in that generation remain, saving the children. Breaker can destroy unused parents or saved children. If there were $R$ rounds and $x$ unused parents were destroyed, then
$$
   mR+x\ge P-(m-1),\qquad
   P_{\rm next}\ge(2m-b)R+x.
$$
As long as at least $m$ parents are present initially, one round is possible. For $b=m$ this gives at least $m$ children. Otherwise with $\rho=(2m-b)/m$ we have $P_{\rm next}\ge \rho(P-m+1)$. Iterating for $\lceil\log_2 D\rceil$ generations loses at most $(m-1)/(1-\rho)$ to rounding, and $\rho=2^{-\alpha}$. The maximum length halves rounded up in each generation. This proves the lemma.

**Lemma 4 (defence).** Suppose $b>m$ and the edges can be partitioned into two families.

* In the first each edge has $m+1$ designated vertices, disjoint across edges.
* The second is composed of loose chains. Their interior joints and private vertices are mutually disjoint, occur in no designated set and are distinct from all chain endpoints. Endpoints may be shared and may occur in designated sets.

If the chain lengths $D_i$ satisfy $\sum_i D_i^{-\alpha}<1$, Breaker wins.

In tracking the chains pretend that both endpoints are already Maker's. Each live interval between such marks has free interior joints and private vertices. Keep the total weight strictly less than one. This excludes a live interval of length one at the beginning of a Maker turn. Consequently every unblocked edge still has at least $m+1$ free vertices, so no turn wins outright.

Suppose Maker takes $k$ interior joints of live intervals. Split at all of them. Use at most $m-k$ replies to protect newly touched designated sets and block every edge whose live private vertices were touched. For now count all children of the splits, including any that these replies might remove. Breaker has at least $r=b-m+k\ge kb/m$ further replies. Erase the $r$ heaviest intervals, or all if fewer. An interval is erased by blocking any one of its edges. The two remaining stretches have at most one marked end each. On each stretch designate the $m$ private vertices and the joint farther from the marked end on every edge. These sets are free and disjoint. For intervals with touched private vertices, first block every touched edge as indicated and use the same orientation, choosing either direction on stretches with no marked ends. Distinct intervals share only their formally marked ends. If an intended blocking move has already been performed, it need not be repeated.

To verify the weight bound let $h>0$ and cap every child weight at $h$. For an interval of length $D$ split into $t+1$ intervals of lengths $d_j$,
$$
   \sum_j \min(h,d_j^{-\alpha})-D^{-\alpha}
       \le h\big(t+1-(t+1)^{-\alpha}\big)
       \le ht\, b/m.                                         \tag{3}
$$
For the first inequality rescale lengths by $h^{1/\alpha}$. The difference with cap one increases when a length below one increases to one. Above one its derivative in that length is nonpositive since the total length is at least that length. Hence all ones attain the maximum. For the second inequality the function $x+1-(x+1)^{-\alpha}$ is concave on $[0,\infty)$, vanishes at zero and has value $b/m$ at one. Here $t$ is an integer. When there are more than $r$ children, including unsplit intervals, choose $h$ equal to the $(r+1)$-st largest weight. Their sum after deleting the $r$ largest equals the capped sum minus $rh$. Now sum (3). The weight cannot increase. Extra erasures only help. This proves Lemma 4.

## 4. The barely supercritical incidence graph

Write $\lambda=1+\varepsilon$ with $\varepsilon\to0$, $N=n\varepsilon^3\to\infty$. Take the ordinary 2-core $B$ of the bipartite incidence graph by pruning nodes of degree zero or one on either side. In $B$ call nodes of degree at least three branches. Suppress maximal paths between branches having only internal degree-two nodes. This gives a multigraph $K$ on the branches, with length $\ell(e)$ measured in incidence edges before suppression. Keep components of $B$ that are cycles separate. Distances and balls in $K$ use unit lengths unless indicated.

**Lemma 5.** There are positive constants $a,A,\tau$ depending only on $s$ such that whp the following statements hold.

1. $K$ has at most $AN$ nodes and $AN$ edges, and $\sum_e\ell(e)\le AN/\varepsilon$. At least $aN$ nodes are left branches of degree three.
2. For any fixed integer $R$, all but $o(N)$ branch nodes have radius-$R$ neighbourhoods that are trees of cubic nodes. There are $o(N)$ kernel edges of length less than six.
3. The subgraph of $K$ consisting of edges of length at most $\tau/\varepsilon$ is a pseudoforest, counting loops and parallel edges.

We give the details because both colours of branches and the lower tail of the lengths matter here.

**Total excess.** For a connected component of the incidence graph the number of incidences minus the number of nodes equals $(s-1)$ times its hyperedge count minus its vertex count. In [3, Theorem 1 and formulas (4)–(6)], Bollobás and Riordan show that the largest hypergraph component has
$$
 (2/(s-1)+o_{\mathbb P}(1))\varepsilon n
 \quad\text{vertices and nullity}\quad
 (2/(3(s-1)^2)+o_{\mathbb P}(1))N.
$$
Nullity is excess plus one. Whp there is no other component of positive excess. Indeed condition on the vertex set and full internal hypergraph of the largest component, resolving ties deterministically by vertex sets. Outside it the law is the independent law subject to the decreasing restriction on competing component sizes and tie order. For instance order sets of equal size lexicographically. Creating a violation by a component persists on adding edges since any genuine enlargement has greater size. The absence of crossing edges imposes no further condition on outside edges. Harris's inequality therefore bounds the probability of another positive excess by its unconditional probability on the remaining vertices. On the typical size range the new normalised parameter is
$$
 (1+\varepsilon)(1-(2/(s-1)+o(1))\varepsilon)^{s-1}
       =1-\varepsilon+o(\varepsilon).
$$
Apply the bicycle estimate in Section 2. Pruning preserves excess in components containing cycles, and trees disappear. Consequently
$$
       \sum_{v\in B}(\deg_B v-2)=\Theta(N)                    \tag{4}
$$
with deterministic upper and lower constants whp.

**Core degrees by deferred matching.** Condition on a typical total number $M$ of edges, so $sM/n$ is bounded above and below by positive constants. First use a model of $sM$ independent choices of left labels, grouped into $M$ ordered right nodes with $s$ slots each. Conditioning on no repeats inside a group and distinct underlying sets costs only a bounded factor, uniformly in this range. Indeed the first event has probability $( (n)_s/n^s)^M$ bounded below, and conditional on it duplicate groups have probability $O(M^2/n^s)=o(1)$. Here $(n)_s$ denotes a falling product. We prove that the probability of (4) with its fixed bounds **and** failure of any required degree or matching estimate is $o(1)$ in this model. Thus we need not transfer a giant-component theorem to a model with repeated vertices.

Conditional on the left counts, the incidence pairing is uniform between the two sets of stubs. Select a degree-one stub by any deterministic rule using only current counts and exposed information. Reveal its partner uniformly on the opposite side and remove the pair. Ignore degree-zero nodes. At termination the remaining pairing is uniform conditional on the history. For analysing the degrees, implement each uniform partner choice by taking the largest remaining independent uniform priority on the opposite side. Priorities are initially independent on the two sides, and a chosen degree-one stub is selected without inspecting its own priority. Conditional on past exposures the relative order on surviving stubs on each side is still uniform. Equivalently, run this procedure only for the peeling and use a fresh uniform pairing at termination.

On each side let $z$ be the last priority removed by a partner choice on that side, or one if none. The nodes of remaining degree at least two and their degrees are precisely those obtained by retaining the original stubs of priority at most $z$ and keeping counts of at least two. Indeed a node selected as a degree-one source had at most one stub below the cutoff then, so will never qualify again. All other nodes have lost only partner stubs. This works at the random stopping cutoffs without an independence assumption on them.

For clarity, at any fixed $z=c\varepsilon$ for constant $c>0$, let $D_i(z)$ count retained stubs in node $i$ on one side. For $j=2,3$,
$$
 \sum_i \binom{D_i(z)}{j}
    =(1+o_{\mathbb P}(1))
 \begin{cases}
 \binom{sM}{j} n^{1-j}z^j & \text{on the left},\\
 M\binom{s}{j}z^j & \text{on the right}.
 \end{cases}
$$
Indeed disjoint stub tuples are independent and the overlapping terms in the variance are $O(\sum_{u=j}^{2j-1} n z^u)=O(nz^j)$ by counting their union. The order-four sum is $o_{\mathbb P}(N)$ by expectation. Thus the total degree of nodes with count at least two is of order $nz^2$, and both the sum of $(D_i(z)-2)_+$ and the number with count at least three are asymptotic to the third binomial sum. Counts at least four contribute $o_{\mathbb P}(N)$ even to the sum of fourth powers, since $x^4\le C \binom{x}{4}$ for $x\ge4$.

These comparisons at finitely many fixed multiples of $\varepsilon$ suffice. On (4) neither cutoff can exceed a large multiple, by the lower bound on excess there. One cutoff is at least a small multiple by the upper bounds on both excesses there. Since the surviving stub totals on the two sides are equal, the other cutoff is at least a still smaller fixed multiple by the degree-two estimates. All these comparisons use monotone statistics. Hence on each side the surviving stub count is $\Theta(N/\varepsilon)$, the number of cubic nodes is $\Theta(N)$ and the sum of fourth powers over branch nodes is $O(N)$, with the contribution from degrees above three $o(N)$. This proves part 1.

**Pairing estimates.** Conditional on such a history, trace an unpaired branch stub to the next branch through degree-two nodes, exposing one matched pair at a time. An unvisited degree-two node has both its stubs free, so the walk continues without a choice. Each match has a uniform partner on the opposite side among unmatched stubs. During any fixed number of completed traces the chance of ending at a specified as yet unpaired branch stub in the next trace is $O(1/N)$. Indeed on either side there remain $\Omega(N)$ eligible branch stubs and, conditional on the side of termination, all of them are symmetric. Similarly the chance of reaching a branch of degree above three is $o(1)$. Exposing a fixed-radius ball from a cubic branch until the first collision or higher degree now proves the neighbourhood claim in expectation and then in probability. An individual trace has probability $O(\varepsilon)$ to terminate in fewer than six steps, by the initial stub counts. Sum over starts for the other assertion in part 2.

For part 3 fix a list of $j$ disjoint pairs of branch stubs. The probability that all become kernel edges of length at most $\tau/\varepsilon$ is at most
$$
                           (C\tau/N)^j.                      \tag{5}
$$
Expose the specified traces in order, stopping at a failure. There are at most $AN$ traces. Taking $\tau$ small ensures that at most half the initial stubs per side can be consumed before stopping, also if we quit a trace as soon as it is too long. At each step the required final stub has conditional chance at most $C\varepsilon/N$ of being the partner. A union bound on the allowed steps gives (5), uniformly in the history.

A nonpseudoforest would contain a subdivision of one of the three bicycles from Section 2, now allowing loops and parallel edges. With $j$ edges such a pattern has $j-1$ vertices of degrees two through four, and $O((j+1)^2)$ shapes. Summing choices of branch nodes and ordered distinct stubs costs at most $(C'N)^{j-1}$ by the fourth moment estimate. Multiply by (5) and sum, decreasing $\tau$ if necessary, to get $O(1/N)$. The uniform estimates transfer under simplicity as explained above. This proves Lemma 5.

## 5. Turning the kernel into a defence

Retain all short kernel edges from part 3 of Lemma 5 as well as the cycle components. On each other kernel edge remove from the static game all its internal **right** nodes, with their hyperedges to be handled as a chain. Such a kernel edge has at least $\tau/(3\varepsilon)$ internal right nodes for large $n$. They are consecutive edges of a loose chain, since each has exactly two incidences in $B$. Its endpoints are the first and last left nodes on the kernel edge. This convention leaves a right branch at either end in the static game.

Here are details verifying the separation in Lemma 4. Nodes pruned from the incidence graph form trees with at most one attachment apiece to the core, as is seen by reversing the peeling. In particular every off-core neighbour of a core right node is private among core edges. Assign to each pruned right node all its children in an orientation away from the core, choosing a left root for an isolated tree component. This gives $s-1$ disjoint designations per such edge, using no core left vertices or private neighbours of core right nodes. Among the remaining static core edges, the incidence graph with their full neighbourhoods is a pseudoforest. Inside $B$ it is a subdivision of the short subgraph with only dangling parts of long edges and the separate cycles added, and outside $B$ only leaves are added to these edges. Use the orientation of Section 2. No interior joint or private neighbour of a removed chain is designated. A kernel loop can give coincident endpoints, which Lemma 4 permits.

Consequently, for $b>m$, the weight to be defended is at most
$$
          A N (3\varepsilon/\tau)^\alpha .
$$
This is below one whp for the stated sufficiently small constant $c_-$ since $N\varepsilon^\alpha=c_-^{3+\alpha}$. The hypothesis $N\to\infty$ holds because $\alpha>0$. This proves the lower assertion for unequal biases.

## 6. Acquiring many short paths

**Lemma 6.** For $\varepsilon\to0$ with $N=n\varepsilon^3\to\infty$, whp Maker can obtain a position as in Lemma 3 with $P\ge c_0N$ and $D\le C_0/\varepsilon$, for positive constants $c_0,C_0$.

We give a deterministic packing argument using only the conclusions of Lemma 5. In $K$ delete all nodes of degree above three and both ends of every kernel edge of length less than six. Let $G$ be the resulting induced graph. It has maximum degree three. For every fixed $R$ at least $aN/2$ cubic left nodes have their entire radius-$R$ balls intact and cubic trees there, whp. Indeed take a slightly larger radius in Lemma 5. Among nodes whose larger neighbourhoods are cubic, at most a constant depending on $R$ times the number of short edges are affected by the second deletion.

Every simple path in $G$ between left nodes expands to a loose path in the hypergraph. Vertex-disjoint such paths give vertex-disjoint full hypergraph paths. To check this, keep all right nodes on the expanded path and include all of their neighbours. The off-core neighbours are private. A degree-two right node on the path uses its two core neighbours on the path. A branch right node has one extra core neighbour, on the unused port. This neighbour lies just inside a chain of incidence length at least six, even if the far end was discarded. It cannot also occur on a used chain or be the extra neighbour at another branch. This proves the assertion including the private vertices.

Moreover one Breaker claim can be represented by deleting at most one node or one edge of $G$, so that no surviving such path contains the claimed vertex in any of its full edges. For a branch left node delete it if present. For a degree-two left node adjacent to a retained branch right node delete that branch, since a path using the adjacent part of its chain must go through the branch. Otherwise a degree-two left node inside a chain only requires deleting that kernel edge if present. For an off-core vertex having a core right neighbour, delete the corresponding branch or the chain containing the neighbour. Other vertices need no deletion. In particular the representation permits a single Breaker claim to affect three routes.

Choose $K_0=m\lfloor\delta N/m\rfloor$ for a small fixed $\delta>0$. First fix $\delta$ small enough to pack at least $4K_0$ candidate left centres with mutual distances greater than 22 in $G$, from the $aN/2$ good nodes above. Greedy packing costs at most the cubic ball volume at radius 22 per centre. This choice of $\delta$ works independently of the later fixed $R>24$. Choose $R$ so large that
$$
                         2^{R-10} > 20 A/\delta .
$$
Maker claims $K_0$ centres over $K_0/m$ turns, always choosing unclaimed candidate centres. Fewer than $2K_0$ Breaker claims are made. This leaves enough candidates even if a chosen centre becomes useless in the represented graph. Record all Breaker deletions. Also discard edges of length greater than $L/\varepsilon$. By the total length bound in Lemma 5 this costs at most $AN/L$ edge deletions. Take $L$ sufficiently large that this is at most $K_0/20$.

We claim that even after up to $2.2K_0$ node or edge deletions in total, provided at most $K_0/10$ claimed centres have been deleted, there must be a surviving pair of distinct claimed centres at distance at most $2R$. Otherwise consider the disjoint surviving balls of radius $R$ about all surviving claimed centres. The Breaker representation never deletes a claimed centre because the only claim represented by deleting that left branch is a claim of the centre itself. In applying the claim we will also allow some centres to have been deleted in a later packing step. We allow at most $K_0/10$ such deletions. Thus at least $0.9K_0$ centres remain.

Each of these centres originally had three directions in its cubic tree. A direction is intact if the full binary subtree in that direction through depth ten from the centre, including its link to the centre, survives. A deletion spoils at most one such direction across these surviving centres by their original separation. Therefore at least $(3\cdot0.9-2.2)K_0=0.5K_0$ directions are intact, at at least $K_0/6$ centres. Count missing forward links from reached nodes at depths less than $R$ in the disjoint surviving balls. Each deleted edge accounts for at most two such links, and a deleted node for at most three. Thus at most $6.6K_0$ links are missing in total. At any centre with an intact direction and at most 100 missing links there are $2^9$ nodes at depth ten in that direction. At least one has its complete descendant tree through depth $R$, since the first loss in each affected tree would give a different missing link. There are at least $(1/6-6.6/100)K_0>K_0/10$ such centres. Their disjoint balls contain more than $AN$ nodes in total, a contradiction. Here we use $K_0\ge\delta N/2$ for large $N$.

Repeatedly take a shortest surviving path between distinct remaining claimed centres and delete all its nodes for packing purposes. No other claimed centre is internal. Each step costs at most $2R+1$ deletions, so at least $\lfloor K_0/(10(2R+1))\rfloor$ paths can be taken within the stated budgets. All expand to disjoint paths containing at most $2RL/\varepsilon$ hyperedges apiece. The only Maker vertices are the claimed centres, which are left branches. Such a vertex cannot occur as a private neighbour on these paths. This proves Lemma 6.

For $b=m$ the stock in Lemma 6 tends to infinity, giving the upper assertion by Lemma 3. For $b>m$, the stock suffices as soon as $N\varepsilon^\alpha$ exceeds a sufficiently large constant, giving the assertion with $c_+$. This finishes Theorem 2. Coupling all boards with the same uniform birth times for edges gives monotonicity in $p$. For a fixed $\lambda>1$ in (1) compare with the upper sequences just proved. Together with Section 2 this completes Theorem 1 and also gives the conclusions for arbitrary eventually bounded probability sequences in [1, Conjecture 5.1].

## 7. Scope

The static defence outside (1) only supplies a lower bound there. In particular, no equality of the game threshold with an orientability threshold is assumed. The argument here cannot force a win by path bisection when $b\ge 2m$, since Breaker can hit all $2m$ children. When $s>m+2$ a path of length one with marked ends can still have more than $m$ free vertices. The existence of a sharp transition at a fixed constant above the giant threshold for those remaining parameters is unresolved here.

## References

1. M. Larcher, [Maker-Breaker Games on Random Hypergraphs](https://arxiv.org/abs/2011.13217), in particular Lemma 4.2 and Conjecture 5.1.
2. M. Lelarge, [A new approach to the orientation of random hypergraphs](https://arxiv.org/abs/1201.5335), Theorem 1.
3. B. Bollobás and O. Riordan, [Exploring hypergraphs with martingales](https://arxiv.org/abs/1403.6558), Theorem 1.
