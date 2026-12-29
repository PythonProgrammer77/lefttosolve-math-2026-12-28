# The diameter exponent of the Gibbs spanning tree on the complete graph

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed proof of Conjecture 1.3 of Makowiec, Salvi and Sun. Research manuscript, awaiting independent review.*

## 1. Result and method

Give the edges of $K_n$ independent uniform $[0,1]$ labels $U_e$. Conditional on these labels sample a spanning tree $T$ with probability proportional to
$$
 \prod_{e\in T} c_e,\qquad c_e=\exp(-\beta U_e).
$$
Write $D_n$ for its ordinary graph diameter. All high probability statements about $T$ below are for the joint law, unless expressly conditioned. The inverse temperatures $\beta=\beta_n\ge0$ are deterministic.

**Theorem.** The following exponent statements hold in probability.
$$
 D_n=\begin{cases}
 n^{1/2+o(1)} & \beta\le n^{1+o(1)},\\
 n^{(1-\gamma)/2+o(1)} & \beta=n^{1+\gamma+o(1)},\quad 0<\gamma<1/3,\\
 n^{1/3+o(1)} & \beta\ge n^{4/3+o(1)}.
 \end{cases} \tag{1}
$$
For example, the middle line means that the probability of lying between $n^{(1-\gamma)/2-\epsilon}$ and $n^{(1-\gamma)/2+\epsilon}$ tends to one for every fixed $\epsilon>0$.

The starting point is the heuristic of [Makowiec, Salvi and Sun, Section 5](https://arxiv.org/abs/2410.16830), abbreviated MSS below. Put $s=n\log n/\beta$ in the intermediate regime. A slightly supercritical graph with parameter $(1+Cs)/n$ has a giant with a kernel on order $n s^3$ vertices. Each kernel edge represents a chain of order $1/s$ edges. A square-root diameter in the kernel suggests $\sqrt{ns^3}/s$. Two dependencies require care. Paths between early vertices can use later edges, so the tree on the first giant cannot simply be sampled in isolation. Also, after reduction in series, the conductances can vary by polynomial factors with exponents much too large for a direct mixing estimate.

We analyze paths of the full tree through several nested giants in the kernel. For excursions which leave a range of labels, a simultaneous tree exchange gives a probability saving per independent excursion. This makes it possible to condition on all tree edges outside an early giant. We then control the cuts damaged by conditioning on the highest conductances inside it. The remaining network has conductance ratios as close to subpolynomial as desired and retains expansion. The proof uses only finitely many levels for any requested exponent accuracy.

We use $P$ in estimates for an unspecified bound $(\log n)^{O(1)}$, allowed to change between occurrences. The exponent may depend on fixed parameters and on the finite number of levels. A graph has inverse polylogarithmic expansion if it has at least $|S|/P$ edges across every cut with smaller side $S$. Loops contribute nothing to cuts. Edge counts in multigraphs include multiplicity.

## 2. Spanning tree tools

### 2.1. The diameter estimate used below

We use a special case of [Makowiec, Salvi and Sun, *Diameter of uniform spanning trees on random weighted graphs*, Theorem 2.3](https://arxiv.org/abs/2311.01808). We give a direct proof for this parameter range to make the dependence on polynomial slack explicit.

Suppose a connected weighted graph has $n^\xi\le M\le n$ vertices, $\xi>0$ fixed. After common scaling suppose every nontrivial cut has total conductance at least its smaller cardinality times $n^{-a}/P$, while all weighted degrees are at most $P n^a$. Given $\epsilon>0$, for all sufficiently small fixed $a>0$ depending on $\xi,\epsilon$, the weighted tree diameter is between $\sqrt M n^{-\epsilon}$ and $\sqrt M n^\epsilon$ with high probability, uniformly subject to these bounds. Loops can be discarded and parallel edges summed for this application, as the law on vertex trees is unchanged.

Indeed, for the lazy conductance walk with stationary probability $\pi$, $\max\pi/\min\pi\le P n^{2a}$. The smaller stationary volume of a cut is bounded above by the volume of its smaller cardinality side, so the lazy conductance is at least $n^{-2a}/P$. Cheeger's inequality and the spectral mixing bound give a uniform relative mixing time at most $P n^{4a}$ (relative error at most $1/2$). See for example [MSS, Sections 2.2 and 2.3](https://arxiv.org/abs/2410.16830) for the walk and Wilson's algorithm. Write $r=\lceil n^\rho\rceil$ with $0<\rho<\min(\xi,\epsilon)/20$. For small enough $a$, after any $r$ or more steps the probabilities of all vertices from any start lie in $[1/(Mr),r/M]$.

Run the walk indefinitely from a specified vertex and keep the list of vertices in its chronological loop erasure, appending on a new visit and truncating at an old list vertex on a revisit. At the first hit of a target, this list gives the tree path in law by Wilson's algorithm. Laziness does not change the list at the hitting time. The probability of missing a specified target up to $H=\lceil Mr^3\rceil$ is at most $\exp(-c r)$ by testing every $r$ steps.

For an upper bound put $l=\lceil\sqrt M r^3\rceil$. If the list has length at least $3l$ at time $t\ge l$, the list at time $t-l$ had at least $2l$ vertices. The next $l$ steps avoided its first $l$ vertices. Indeed the first hit of that prefix truncates to length at most $l$, leaving too little time. Conditional on the history at $t-l$ the avoidance probability is at most $\exp(-c l^2/(Mr^2))$ by testing every $r$ steps. Union over $t\le H$ and all ordered endpoint pairs gives the upper bound.

For the lower bound choose the target independently and uniformly. Put $m=\lfloor\sqrt M/r^3\rfloor$, $l_0=\lfloor m/(3r)\rfloor$. For a fixed $m\le t\le H$, set $s'=t-m$. Except with probability at most $C m^2r/M$, both of the following hold.

* No two equal vertices in the walk interval $[s',t]$ occur at times separated by at least $r$.
* During $[s'+r,t]$ there is no visit to the first $l_0$ vertices of the list at time $s'$ (or the entire list if shorter).

These bounds follow by conditioning on the earlier time and using the upper mixing bound. After the initial $r$ steps of the interval, if at least $l_0$ of the old list vertices have survived continuously, they survive to $t$ by the second condition. Otherwise the surviving old prefix can no longer be hit. Here old means entries already on the list at $s'$ that have never been popped since. All later deletions then truncate at vertices entered after $s'$. A final list of length below $l_0$ is impossible. Indeed the last $m-r$ steps are accounted for by entries of the final list, each with at most $r$ time indices. For this last fact, an entry's initial insertion and its last visit before moving on in the final list enclose all the steps erased back to that entry, and these consecutive blocks partition the walk. A block meeting the last $m-r$ steps must start after $s'$ by the old-prefix observation. Its length is at most $r$ by the first condition.

The probability of hitting the uniform target before $m$ is at most $m/M$. For each later deterministic $t$ the probability that the list is short and the target equals the current vertex is at most $C m^2r/M^2$, by independence of the target from the infinite walk. Summing to $H$ costs $O(r^{-2})$. With high probability the path thus has at least $l_0$ vertices, proving the lower bound. The distinction between edge and vertex counts is immaterial in these estimates.

### 2.2. Exchange at several edges

Scale all conductances by any common factor. Fix $k$ pairs $x_i,y_i$ and distinct actual edges $f_1,\ldots,f_k$. Orient the edges arbitrarily. Let $L_i$ be the signed incidence vector on edges of the oriented tree path from $x_i$ to $y_i$. Then
$$
 \Pr_T\{\det(L_i(f_j))_{i,j=1}^k\ne0\}
 \ \le\ \prod_{i=1}^k R_{\rm eff}(x_i,y_i)\prod_{j=1}^k c_{f_j}. \tag{2}
$$
On this event all $f_j$ are in the tree. Replace them by distinct marked unit-conductance edges joining the specified pairs. The result is a tree. Indeed the columns of a reduced incidence matrix indexed by the original tree form a basis, the new columns have coordinates $L_i$ in that basis, and the stated minor is nonsingular. This map is injective with prescribed $f_j$. The sum of tree weights containing the marked edges in the augmented graph, divided by the original tree partition function, is at most $\prod_i R_{\rm eff}(x_i,y_i)$. To see it, contract the marked edges one at a time. The ratio of partition functions after and before each contraction for a unit added edge is its endpoint resistance in the network before adding it, by the matrix-tree theorem or Kirchhoff's formula. Contraction decreases resistances. This proves (2), including the case of edge-disjoint paths charged to one different edge each.

In particular, in the graph $G_p=\{U_e\le p\}$, simultaneously for every pair connected at $p$, their tree path stays in $G_q$ with probability at least $1-n^5\exp(-\beta(q-p))$ when $p<q$. This follows conditionally by (2) with $k=1$, $R_{\rm eff}\le n e^{\beta p}$ and a union bound, as in MSS Lemma 4.3.

### 2.3. Passing from a giant to the full tree

Write $A(p)$ for the largest component of $G_p$ and $T[X]$ for the minimal subtree of $T$ containing a set $X$. We record an elementary estimate in the parameter range needed here. Suppose $s=o(1)$, $ns^3\ge n^\zeta$ for a fixed $\zeta>0$ and $\beta s/n\ge\log n$. For sufficiently large fixed $j$, with $p_*=(1+j s)/n$,
$$
 \operatorname{diam} T\le\operatorname{diam}T[A(p_*)]+P/s
 \quad\text{with high probability}. \tag{3}
$$
Here and below a component in a vertex argument denotes its vertex set. One can also use the diameter reduction of MSS Proposition 4.2 with its stated hypotheses and a larger additive error. We give details for (3).

Use a sequence $z=j s,(5/4)j s,\ldots$ stopping when $z\ge1/\log n$, possibly at the start. At each parameter $p=(1+z)/n$ the giant has at least $3zn/2$ vertices and the other components have size at most $P/z^2$, simultaneously with high probability. Use the existence estimate in [Addario-Berry, Broutin and Reed, *Critical random graphs and the structure of a minimum spanning tree*, Theorem 15](https://doi.org/10.1002/rsa.20241) with $f=zn^{1/3}$ and [MSS, Theorem 2.11](https://arxiv.org/abs/2410.16830) with parameter $10\log n$. Here $f$ grows at least as a power of $n$, and there are $O(\log n)$ levels. Consecutive giants are nested since the previous one is larger than any nongiant component at the next level.

Given its vertex set, the graph at $p$ outside the giant has the ordinary independent-edge law conditioned that no competing component beats it (use a fixed tie rule). The conditioning has probability $1-o(1)$ uniformly for giant sizes in the indicated range. Indeed the outside mean degree is at most $1-z/2$, so subcritical component sizes are $O(z^{-2}\log n)$ with high probability. This last estimate follows by domination by binomial branching and a Chernoff bound on the offspring sum needed to reach that size. Future labels outside are subject only to the same conditioning. At $q=(1+(5/4)z)/n+7\log n/\beta$ the outside mean is at most $1-cz$ if $j$ is large enough. The probability of any simple path of length $l$ in this outside graph is at most $(1+o(1))n(1-cz)^l$ by counting paths. Take $l=C_2 z^{-1}\log n$. By (2), all tree paths between vertices of the next giant lie in $G_q$ except with probability $O(n^{-2})$. Thus every vertex of that giant is within $l+1$ tree steps of the earlier one. The bounds sum to $P/s$ with a vanishing total failure probability.

For the final giant, the following argument also applies to a fixed supercritical parameter $\lambda/n$ with $\lambda>1$, when the giant has positive limiting fraction and the other components have logarithmic size. Given $G_p$, run a conductance walk from any specified vertex until hitting the giant. Regard each entire component as discovered on its first visit. At the first exit from the union of discovered components, the landing vertex is uniform among undiscovered vertices under the conditional averaged walk law. Indeed all labels from the visited components to those vertices are independent uniforms on $(p,1]$ before revealing the walk. Permuting their undiscovered endpoints preserves their law and every transition probability in the history up to exit, including the denominators. Internal edges of undiscovered components do not enter these probabilities. This applies anew to each possible history. Hence the probability of avoiding the giant through $r$ discoveries after the start is at most $(1-|A(p)|/n)^r$. At the last level $|A(p)|/n\gtrsim1/\log n$ and other components have size at most $P$. With $r=C_3\log^2 n$ the walk range before hitting the giant is at most $P$ except with probability $O(n^{-3})$ on the good graph event. By Wilson's algorithm one can first generate $T[A(p)]$, then start from the specified vertex and stop on that subtree. The range bound applies by domination by a walk stopped on the giant, even conditional on the environment before averaging. Union bound over the starting vertex proves (3).

## 3. A reduction by levels

Here is the network argument. Everything through Section 4 is conditional on a fixed environment. Events about the original tree in the argument are high probability under its original law. In particular we will not replace its law by the law conditioned to stay inside a prescribed subgraph.

### 3.1. Setup

Scale the conductances to $c_e=n^{-t_e}$, where
$$
 t_e=\beta(U_e-1/n)/\log n .
$$
A connected part of the network is represented by a graph $K$ with $N$ vertices and maximum degree at most $P$. Its edges represent internally vertex-disjoint chains, with one microscopic edge per chain allowed. The *level* $t(f)$ of an edge $f$ of $K$ is the maximum of $t_e$ along its chain. Write $K_u$ for edges of level at most $u$. We assume for every chain
$$
 \sum_{e\in f} n^{t_e}\le P n^{t(f)},\qquad
 \sum_{e\in f:\,t_e>u} n^{-t_e}\le P n^{-u} \tag{4}
$$
at the finitely many thresholds $u$ used below. In particular the series conductance is between $n^{-t(f)}/P$ and $n^{-t(f)}$.

Fix positive constants $a=u_0<u_1<\cdots<u_J<u_{J+1}$, with $J\ge2$. Assume the following properties.

* In $K_{u_i}$ there are nested components with vertex sets $A_i$ for $0\le i\le J$. Denote their edge sets by $E_i$. Each has diameter at most $P$. The graph on $A_0$ has inverse polylogarithmic expansion and $|A_0|\ge N/P$.
* The graph induced by $K$ outside $A_J$ has components of size at most $P$. With high probability all tree paths between vertices of the subdivision of $E_J$ stay in the subdivision of $K$. Denote this event by $\mathcal L$. In particular all tree paths between $A_J$ vertices follow full chains of $K$.
* For $0\le i<J$, the graph with edges $K_{u_{i+2}}\setminus E_i$ has components of size at most $P$. For $i=0$ this holds even upon adding
$$
 F=\{f\in E_0:t(f)<-a/2\}.
$$
In this enlarged graph, denoted by $H_0$, each component has bounded cycle rank, meaning at most a constant independent of $n$. Cycle rank is edges minus vertices plus components.

We assume $N$ is between a fixed positive power of $n$ and $n$. We often use an edge set as the graph with that edge set. Distances or sizes called polylogarithmic in this section refer to $K$ and its edges, before chain lengths are restored.

### 3.2. Localizing excursions

For each $i$, consider simple paths of $T$ between vertices of $A_J$ with no internal vertex of $A_i$. On $\mathcal L$ they project to simple paths in $K$. We claim that with high probability their lengths are at most $P$. Moreover for such paths with endpoints in $A_i$, given the initial vertex there is a deterministic set of at most $P$ possible vertices and edges containing the whole projected path. Deterministic here and below means fixed given the environment, before sampling $T$.

For $i=J$, this follows from the size of the components off $A_J$ and the degree bound, including the possibility of direct edges. Descend in $i$. Split a path at its $A_{i+1}$ vertices. Its two end pieces have bounded polylogarithmic length by induction, as does the whole path if it meets at most one such vertex. In the case of both endpoints in $A_i$ no end pieces are needed. The pieces between consecutive $A_{i+1}$ vertices are called excursions. Except for a direct path consisting of a single edge in $E_i$, none of the path uses $E_i$ since both endpoints of such an edge would be in $A_i$.

Call an excursion expensive when it uses an edge above $u_{i+2}$. Runs of the other excursions stay within components of $K_{u_{i+2}}\setminus E_i$ and have length at most $P$ by simplicity. There cannot with appreciable probability be $k$ expensive excursions in sequence separated by such runs, for a sufficiently large constant $k$. Indeed the first start can be chosen in at most $n$ ways. From any start the endpoint and a chain containing an edge above $u_{i+2}$ have at most $P$ choices by the deterministic sets at level $i+1$. From that endpoint the next start has at most $P$ choices. Each pair is joined inside $E_{i+1}$ by a path of resistance at most $P n^{u_{i+1}}$ by (4). Summing (2) over the microscopic edges in the specified chains, using the second bound of (4) and edge-disjointness of excursions, bounds the probability by
$$
 n P^k n^{-k(u_{i+2}-u_{i+1})}.
$$
Take $k>2/(u_{i+2}-u_{i+1})$. This union bound is applied to witnesses under the original law. Failure of the previous induction event is charged separately.

Thus only a bounded number of runs and expensive excursions need be followed. Their total length is polylogarithmic. Starting from a given $A_i$ vertex and alternating the deterministic component neighborhoods and the possible excursion sets from level $i+1$ a bounded number of times gives the deterministic assertion as well. This completes the induction.

### 3.3. Exterior identifications

Condition on the status in $T$ of every microscopic edge outside the chains of $E_0$. The present exterior edges form a forest. Each component of this forest meets the retained network, by connectedness of the full tree. On $\mathcal L$ no exterior component can identify an internal chain vertex of $E_0$ with any distinct vertex of the retained network. Indeed any such tree path would have to stay in the subdivision of $K$, where both edges at the internal vertex are retained. In the application without chains this assertion is vacuous.

Thus the exterior forest identifies only vertices of $A_0$ with one another. Write $\sim$ for this equivalence. Such identifications are among deterministic sets of at most $P$ possibilities per vertex, as we now show. The argument will also control the cycle ranks of $F$ in the identified graph.

Enlarge $H_0$ by links realizing the relation on $A_0$. Within each exterior tree we use all links between consecutive $A_0$ visits, that is, all paths with both endpoints in $A_0$ and no internal $A_0$ vertex. These generate the relation. Their possible endpoints and paths lie in deterministic sets of size at most $P$ per start by Section 3.2. Several links may overlap within the same exterior tree. We use the rank form of (2) to handle this.

Take a shortest sequence of these consecutive-visit links between $H_0$ components. Its $k$ links project to a simple path in the graph of components. Their signed tree path vectors are linearly independent on restriction to the microscopic edges with $t_e>u_2$. Indeed a linear combination vanishing on those edges would be a flow supported on the subdivision of $K_{u_2}\setminus E_0$ with divergence only at link endpoints. A partially traversable chain cannot transmit net flow between its endpoints. Hence the total divergence in each $H_0$ component would be zero, contradicting independence of the incidence columns of a simple path unless all coefficients vanish.

A nonsingular minor can therefore be chosen on $k$ costly microscopic edges in the union of the link paths. For fixed $k$, each link after the first can start at any vertex of the preceding $H_0$ component, giving at most $P$ choices. There are at most $nP^{O(k)}$ choices for endpoints and witnessing chains, since all chains lie in the deterministic sets for the links. Using (2) and (4) gives a bound
$$
 nP^{O(k)} n^{-k(u_2-u_0)} .
$$
Taking a sufficiently large fixed $k$, we conclude that the enlarged components are contained in deterministic sets of at most $P$ vertices. The same holds for all chains of all consecutive-visit links in each such component.

In fact the rank of the restrictions of *all* those links in any one enlarged component to the costly columns is bounded by a constant with high probability. Otherwise choose $k$ independent rows and witnessing columns within the deterministic sets just obtained. The same bound applies with a starting vertex locating the enlarged component. Let the rank bound be $k_0$.

We spell out why this gives a bounded cycle rank in the image of $F$. Inside one enlarged component, consider the tree paths in the exterior forest realizing the identifications, pruned to the minimal subtrees connecting their $A_0$ vertices. Project to $K$. They form a forest $B$ disjoint in edges from $F$. In this projection mark edges above $u_2$. Upon deleting the marked edges, in each original tree let $l$ count the resulting components containing its $A_0$ vertices. The sum of $l-1$ is at most $k_0$. Indeed paths between terminals generate all divergences of total zero on the terminals of each tree. Summing divergence in each remaining component factors through the flow on marked edges, and the rank of the resulting map is exactly that sum. The use of microscopic marked columns gives the same rank since a path crosses a chain in full.

The unmarked forest edges belong to $H_0$. For bounding the cycle rank after identification it suffices to connect the terminal-bearing pieces by $l-1$ abstract edges forming any tree on those pieces, discarding the pieces without terminals. This realizes the same equivalence on $A_0$. To bound the number of $H_0$ components contributing to any one component of the image of $F$, note that each extra edge joins at most two of them, and $F$ itself lies in $H_0$. Thus at most $k_0+1$ contribute to a connected component. Each has bounded cycle rank and we add at most $k_0$ edges. Deleting unused edges and contracting the identification forest cannot increase cycle rank. This proves the required assertion, also for loops and parallel edges.

Finally, paths of the exterior forest joining two $A_0$ vertices have at most $P$ kernel edges. Their $A_0$ visits belong to a single class of size at most $P$, and Section 3.2 bounds each intervening excursion.

## 4. Preserving expansion under conditioning

### 4.1. The series network

By the weighted spanning tree measure, given the exterior statuses the remaining edges have tree law after deletion of absent edges and contraction of present ones. On the exterior outcomes just proved typical, the remaining network consists of the chains of $E_0$ with their endpoints identified by $\sim$. A spanning tree uses each chain either in full or with exactly one missing edge, since the internal vertices have degree two. This includes chains closed to a loop, for which the second possibility is mandatory. The full chains induce a tree on the identified endpoints. Factoring the weight sums over omitted edges gives precisely the series conductances in (4) as weights for this tree. Denote the resulting graph by $M_0$, retaining the names of the original edges, and its random tree by $T_0$.

All conclusions about the sizes of the exterior classes, possible identifications and cycle ranks in Section 3.3 are properties of the exterior statuses. We apply the conditional law just described on such statuses, without imposing any additional event on $T_0$.

Call $F$ the auxiliary graph in $M_0$ formed by the edges below level $-a/2$, as in Section 3. Its components have size at most $P$ and cycle rank bounded by a constant $d$. The maximum degree in $M_0$ is at most $P$. Call edges with $t(f)<-a$ fast. Each fast edge has conductance at least $n^a/P$. Every edge outside $F$ has conductance at most $n^{a/2}$.

### 4.2. Splits inside the auxiliary components

Inside each component $C$ of $F$, retain in a forest $B_C$ just the edges of $T_0$ belonging to $F$ there. Call a fast edge separated if its ends are in different components of $B_C$. The following estimates hold uniformly in the good exterior outcomes.

1. With high probability, simultaneously in all $C$, the number of separated fast edges is bounded by an absolute constant for the fixed parameters.
2. For any specified $l$ distinct components, the probability that all contain separated fast edges is at most $(P n^{-a/2})^l$. This probability estimate itself is unconditional given the exterior.

Here is the exchange argument. Suppose $l$ specified fast edges form a forest after contracting the corresponding $B_C$'s and are separated. Remove from $T_0$ all edges outside $F$ incident to their auxiliary components. There are at most $lP$ possible removals, including those with both ends in the same component. The proposed edges can now be inserted without cycles, since each affected $B_C$ is isolated from the rest. Complete to a spanning tree using removed edges. Exactly $l$ edges are left out. Given their identities the map is injective, and the input weight is at most $(P n^{-a/2})^l$ times the output weight. Choosing the omitted edges costs at most $\binom{lP}{l}\le(eP)^l$, absorbed in $P^l$. Taking one fast edge in each specified component costs only another $P^l$ and proves the second assertion. Within a single component, the graph of separated fast edges after forest contraction has cycle rank at most $d$. If there are at least $l+d$ such edges, one can choose $l$ forming a forest. The same bound, with $l$ fixed sufficiently large and a union over components, proves the first assertion.

### 4.3. Counting cuts

Expose membership in $T_0$ of just the fast edges. Contract present ones and delete absent ones, obtaining a connected graph $M_1$. Its vertex classes on the original $A_0$ have size at most $P$. This graph has inverse polylogarithmic expansion with high probability.

To prove this, take a cut in $M_1$ and pull it back to $A_0$. Work on the side of smaller original cardinality, splitting this side further into its connected components in $M_1$. For one such connected piece let $S$ be its preimage in $A_0$ and $b$ its original edge boundary in $E_0$. Then $|S|\le P b$ by expansion. The possible $S$ for a given $b\ge1$ number at most
$$
 n P^{O(b)}. \tag{5}
$$
Indeed $S$ is connected using original edges and the allowed exterior identifications. Each original connected part has at least one original outgoing edge since $E_0$ is connected, so at most $b-1$ exterior links suffice. Use a search from a chosen start, testing all original neighbors in a fixed order, accepting undiscovered neighbors except at recorded rejections. Also test the at most $P$ possible exterior neighbors per vertex, rejecting by default and accepting only at recorded successes. A spanning tree of the parts supplies the successes. At most $P b$ trials occur. Recording at most $b$ indices of each kind costs $P^{O(b)}$ by the binomial bound, proving (5).

Write $b'$ for the surviving boundary in $M_1$, counting multiplicity. Crossing fast edges are all absent from the tree. In a component $C$ of $F$ with no surviving crossing edge, every crossing edge is separated, since any tree connection within $F$ would have to cross. If a component contains surviving crossing edges, the number of crossing fast edges which are not separated is at most $d$. Indeed each such absent edge creates a distinct fundamental cycle when added to $B_C$, and their number is bounded by the cycle rank. Thus, on the high probability event in the first assertion of Section 4.2, with its bound denoted by $d_1$, we have
$$
 b\le (1+d)b'+ d_1\,\#\{C\text{ with a separated fast edge crossing }S\}.
$$
If $b'< b/(2+2d)$, a positive constant fraction of $b$ distinct components among at most $b$ candidates must have separated edges. Given $S$ and the exterior data the candidates are fixed. By (5) and Section 4.2 the probability of this for any $b$ above a sufficiently large constant is at most
$$
 \sum_{b\ge b_0} nP^{O(b)}2^b (P n^{-a/2})^{\lceil b/(2d_1)\rceil}=o(1),
$$
taking $d_1\ge1$. For smaller $b$, connectivity gives $b'\ge1$. Summing over the connected pieces proves the expansion assertion, since the chosen original side has at least as many vertices as the smaller quotient side.

### 4.4. Diameter conclusion

All surviving nonloop weights are between $n^{-a}/P$ and $n^a$ and degrees are at most $P$. There are between $N/P$ and $N$ vertices. Section 2.1 applies to the conditional tree in $M_1$ since expansion is a property only of the exposed statuses. Choose $a$ sufficiently small for the required accuracy and a fixed lower power bound on $N$. With high probability the diameter of that tree is between $\sqrt N n^{-\epsilon}$ and $\sqrt N n^\epsilon$ for any prescribed $\epsilon>0$, absorbing polylogarithms by first using a smaller error.

Let $L_{\max}$ be the maximum chain length. Paths of the full tree between $A_0$ vertices can only be longer than their projections to this last tree. For the upper bound, a path in the quotient tree lifts through classes of at most $P$ original vertices. A present fast edge costs at most $L_{\max}$, and each intervening exterior identification costs at most $P L_{\max}$ by Section 3.3. Between $A_J$ vertices there may in addition be two end segments without internal $A_0$ vertices, or a whole path without such visits. These cost at most $P L_{\max}$ by Section 3.2. Consequently
$$
 \operatorname{diam} T[A_J]\le P L_{\max} \sqrt N n^\epsilon .
 \tag{6}
$$
Also some path in $T[A_0]$ traverses at least $\sqrt N n^{-\epsilon}$ whole kernel edges. In the application to long chains we will bound the length of every such simple kernel path from below. All events used to lift the conclusion have high probability under the full law. Only the exposed statuses were used when applying a conditional spanning tree law.

## 5. Random graph estimates for the levels

We give details of the estimates, in part because we need a bounded cycle rank in addition to small component sizes. Consider either of the following processes on $N$ vertices, with $N$ at least a fixed power of $n$.

* In the pairing process the degrees $d_v\ge3$ satisfy $N^{-1}\#\{v:d_v=3\}\to1$ and $N^{-1}\sum_v e^{c d_v}=O(1)$ for some fixed $c>0$. Pair the half-edges uniformly and mark each pair by an independent uniform variable. Open pairs up to probability $q$.
* In the independent process use the usual random graph process with edge probabilities $\lambda/N$.

In the first process use the full degree as vertex mass. In the second use unit mass. The thresholds of interest in this section are fixed or converge to fixed values, strictly on one side of $1/2$ for $q$, or $1$ for $\lambda$. In the pairing case take the supercritical thresholds strictly below one.

### 5.1. Components, tails and expansion

At a fixed supercritical threshold (or one with a fixed supercritical limit) there is with high probability one giant of order $N$, with inverse polylogarithmic expansion and polylogarithmic diameter. Off the giant, and in the entire graph at a subcritical threshold, the components $C$ have masses $v(C)$ satisfying, for some fixed $b>0$ and $B<\infty$,
$$
 \sum_C e^{b v(C)}\le BN \tag{7}
$$
with high probability. All these small components have cycle rank at most one and only polylogarithmically many have a cycle. The constants can be chosen uniformly for supercritical thresholds on compact ranges away from criticality. The small-component bounds in the pairing case can be taken uniform up to $q=1$.

Here are proofs. Explore the pairing process from a vertex by pairing an active stub at a time. A new vertex is discovered only via an open pair. For the first $\rho N$ trials, the total mass of vertices touched in any way is a small fraction of the total if $\rho$ is small enough. Indeed at most $2\rho N+1$ vertices were touched, and the exponential moment bounds the mass of any such set. At a supercritical threshold, a fresh untouched partner and an open mark give active-count increment at least one, a closed pair to an untouched vertex gives $-1$, and in all cases the increment is at least $-2$. The conditional drift of these bounded lower bounds is strictly positive by small enough $\rho$. Thus the probability of reaching $k\le \rho N$ trials but having fewer than $c_1 k$ active stubs at that time is at most $C e^{-c_2 k}$. This follows from the conditional exponential moment of the negative of the bounded lower increment, restricting to histories still active at each trial. This includes termination at trial $k$. A completed component explored in $k$ trials has mass between $k$ and $2k$.

In the subcritical pairing case the positive addition to the active count, after removing the tested stub, is bounded by $d_v-1$ for an open partner at $v$, and zero for a closed pair. Its conditional mean is at most
$$
 q\,\frac{\sum_v d_v(d_v-1)}{\sum_v d_v-2\rho N-1}<1-c_3,
$$
for small $\rho$, since the ratio before depletion tends to two. There is a uniform small positive exponential moment. Thus the probability of surviving $k$ trials is at most $C e^{b_1 d_{\rm start}-c_4 k}$ up to $\rho N$, with $b_1$ as small as necessary. This gives the exponential tail averaged over starts and rules out larger components with high probability.

For the independent process, exploring one queued vertex per step gives binomially many new vertices with trials equal to the number still unseen. In the supercritical case until a small fraction is discovered these dominate a binomial with mean at least $1+c_5$. If that fraction has been reached by step $k\le\rho N$, at least $c_1 k$ vertices are still queued for small enough $\rho$. Thus we have the identical positive drift estimate by binomial tails. In the subcritical case dominate by offspring $\mathrm{Bin}(N,\lambda/N)$. These arguments also give the supercritical lower drift estimate uniformly for growing $\lambda=O(\log n)$ bounded away from one.

For completeness we detail the implications of the drift bounds.

* In the supercritical case two different components both requiring at least $\lfloor\rho N\rfloor$ trials have exponentially small probability, even after taking a union over their starting points. Run the first exploration for that many steps. Except with exponentially small probability it leaves linearly many active stubs or queued vertices. In the pairing model the second disjoint exploration has probability bounded below at each of its first $c_6N$ trials to join that frontier, since each trial consumes at most one of its stubs and we take $c_6$ small. The same holds for the independent process using unrevealed edges to the first queue. In the latter exploration one need only run until the first contact, and disjointness excludes already discovered starting points.
* The expected sum in (7), truncated to completed components of mass at most $C_4\log N$, is $O(N)$ by the exponential tails, for small $b$. Choose $C_4$ large enough first so that with high probability there are no larger completed components before the linear trial cutoff. In the pairing case a mass between $C_4\log N$ and $2\rho N$ at completion after more than $\rho N$ trials can also be excluded by applying the positive drift argument up to $2\rho N$, decreasing $\rho$ initially. In the independent case the mass is the trial count. The truncated sum concentrates to within $o(N)$ by bounded differences. A change of one edge or a switch of two pairs affects at most a constant number of components before and after, giving change $O(e^{b C_4\log N})$. Take $b C_4<1/4$. Expose the pairing by a random permutation and the marks independently, using the transposition coupling for the permutation martingale. For independent edges use the variance bound by resampling each edge, with probability $O(\lambda/N)$ of a change. These bounds give variance $o(N^2)$. They apply also to the number of vertices in small components.
* A linear component exists with high probability in the supercritical case. For a uniform starting vertex, the exploration up to any fixed number of trials converges to the tree exploration with forward offspring $\mathrm{Bin}(2,q)$ (three trials at the root) or $\mathrm{Poisson}(\lambda)$, respectively. This follows directly by the fresh partner rule or the binomial limit. The limiting process has positive survival probability. The exponential bound for termination between a large fixed cutoff and $C_4\log N$, and the preceding concentration, leave a positive fraction of vertices in larger components. Uniqueness as above then gives the claim. For growing $\lambda$ one may also use monotonicity from a fixed supercritical value.
* For small components, two surplus edges have probability at most $P/N^2$ per start before the logarithmic size cutoff. In the pairing exploration two pairings to already discovered vertices are needed, each having conditional probability at most $P/N$ by the degree bound. In the independent process expose edges to other discovered vertices separately, at most $P$ tests with success probability $\lambda/N$. One surplus has probability at most $P/N$ by the same proof. Union bound and Markov's inequality give the cycle assertions.

We include the expansion argument. For a fixed starting point, the probability that its *entire* component has mass in $[k,2k]$ below a sufficiently small linear cutoff is $O(e^{-c_7 k})$. For two components of mass at least that cutoff it is $O(e^{-c_8 N})$ after a union over starts, by the two-frontier argument with smaller exploration constants. The same bounds up to a factor $C^l$ hold if we force any specified $l$ possible edges closed. In the independent process this follows by conditioning on their absence. In the pairing process fix stub pairs and, conditionally on the matching, condition their marks to be closed when paired, at a cost at most $(1-q)^{-l}$. Here the thresholds for expansion have $q$ bounded away from one.

If a connected part of the giant with smaller mass than its complement in the giant has boundary at most $c_9 k/\log N$ and mass in $[k,2k]$, force this boundary closed. There are at most $N^{O(c_9 k/\log N)}$ choices, harmless for small $c_9$ and $k\ge C_5\log N$. For a part above the linear cutoff, its complement might split. In that case, if it contains no component of mass at least a small fixed fraction of $N$, one must also exclude an aggregate of smaller pieces. The following argument avoids that issue.

For a cut with both sides of linear mass and at most $l\le c_9 N/\log N$ crossing edges, consider each side directly. With high probability every connected set of mass at most $\rho' N$ *inside the giant* has boundary at least its mass times $c_{10}/\log N$, by the preceding small-set argument, connectivity for masses below $C_5\log N$, and a sufficiently small fixed $\rho'$. Thus if one side breaks into original induced components of mass at most $\rho' N$, their summed boundary already gives the result. Otherwise both sides have a connected part of mass at least $\rho' N$. Closing all crossing edges leaves two large components, excluded by the two-frontier estimate and the same deletion union bound. This proves expansion in mass, and hence in vertex count. Polylogarithmic diameter follows by growth of balls and the polylogarithmic maximum degree (by binomial tails in the independent case).

### 5.2. Adding a small increment of edges

At a fixed supercritical level isolate the giant vertices, keeping all edges off the giant. Optionally, on the giant vertices keep just the edges from a fixed subcritical level instead of isolating them. Each component of that earlier level is either wholly inside or wholly outside the giant. Thus the resulting graph satisfies (7) and the cycle assertions. Add all edges of the process born in a sufficiently small further parameter interval. The resulting graph still has polylogarithmic component sizes and bounded cycle ranks with high probability.

Here are details conditional on the open graph, including the marks of open edges. In the pairing case the remaining stubs are uniformly paired, with independent conditional marks above the threshold. There are linearly many such stubs with high probability. In the independent case the remaining possible edges are independent and have conditional opening probability at most $C\Delta/N$ for parameter increment $\Delta$. Explore components treating each retained base component as a unit.

In the pairing case queue all remaining stubs of an encountered unit. For each processed stub the added workload has conditional exponential moment at a small fixed $\theta>0$ bounded by
$$
 1+\frac{C\Delta}{N}\sum_C v(C)(e^{\theta v(C)}-1)
 \le 1+C'\Delta\theta
$$
up to $O(\log N)$ trials, since an open pair to a new unit can add at most its mass. The denominator uses a linear lower bound on remaining stubs. For independent edges, queue vertices and test from one queued vertex to the unseen units. The corresponding bound is $\exp(C'\Delta\theta)$ by multiplying the bounds for those units. In both cases removing the processed item gives strictly negative drift with an exponential tail bound for sufficiently small $\Delta$. The initial workload is $O(\log N)$, so a union bound gives at most $O(\log N)$ processed items per exploration and polylogarithmic total mass. Pairings that join discovered units or extra edges within the explored set yield at most one additional surplus per exploration with high probability by the same two-collision estimate as before. In the independent case one may test successively and mark a unit discovered on its first successful test. No two initially cyclic units merge with high probability. Start from each of the at most $P$ such units and observe that the probability of discovering any other in the polylogarithmically many trials is at most $P/N$. Thus cycle rank at most two suffices. The allowed increment can be chosen uniformly on fixed compact supercritical ranges, with subcritical level fixed if used.

### 5.3. The last level

In the pairing process, for $q$ sufficiently close to one but fixed, the full graph induced off the $q$-giant has polylogarithmic components with high probability. To see this, the sum of squared masses of outside components divided by $N$ is $o(1-q)$ in the successive limits $N\to\infty$, $q\uparrow1$. Indeed the fraction of vertices outside converges to $((1-q)/q)^3$ by the tree exploration and small-component tails. The forward extinction equation for a single branch is $x=1-q+qx^2$, giving that probability at the root. The number of outside components is at most the number of such vertices. Apply Cauchy-Schwarz to their squared masses using (7) for the fourth moments, uniformly near one. There are $(3+o(1))(1-q)N$ unpaired stubs after the open pairs are revealed. In the workload estimate for the remaining matching, explore only outside units, counting partners in the giant as zero workload. The mean addition per trial is at most the outside squared mass sum divided by the remaining stub count. It is below $1/2$ for the chosen $q$. The same exponential drift estimate holds by (7), taking $\theta$ sufficiently small after fixing $q$. This proves the claim.

For the independent process take a fixed large level $\lambda$ and a fixed additional increment $D_0>0$. The graph at $(\lambda+D_0)/N$ induced off the $\lambda$-giant has polylogarithmic components. Indeed the outside fraction converges to the smaller solution of $x=e^{-\lambda(1-x)}$ by the same exploration argument. This is exponentially small in $\lambda$. Conditional on the giant vertex set, which has more than half the vertices, the outside graph is unrestricted, so the assertion follows by subcritical exploration.

## 6. Barely supercritical application

First suppose
$$
 s=n\log n/\beta=o(1),\qquad ns^3\ge n^\zeta
 \tag{8}
$$
for a fixed $\zeta>0$. We will show
$$
 D_n=\frac{\sqrt{ns^3}}{s}\,n^{o(1)}. \tag{9}
$$
Choose $j$ large, $C=j+8$, $p_*=(1+js)/n$ and $p_+=(1+Cs)/n$. Use the kernel $K$ of the giant at $p_+$, obtained by taking the 2-core and suppressing paths of degree-two vertices. A kernel edge represents the entire corresponding path. We first discuss typical properties of the labeled environment, before sampling the weighted tree.

### 6.1. The kernel model

We use [Ding, Kim, Lubetzky and Peres, *Anatomy of a young giant component in the random graph*, Theorem 2](https://arxiv.org/abs/0906.1839), abbreviated DKLP. Their one-way contiguity says that events with vanishing probability in the following model have vanishing probability for the giant. Let $\mu<1$ be conjugate to $1+Cs$, so $\mu e^{-\mu}=(1+Cs)e^{-(1+Cs)}$ and $1-\mu\sim Cs$. Sample the kernel degrees from $n$ Poisson variables of common random mean $\Lambda$ with normal location $1+Cs-\mu$ and variance $1/(Csn)$, keeping degrees at least three and conditioning their sum to be even. The mean is $(2+o(1))Cs$ with high probability by (8), so only positive values need be considered. Take the random multigraph of these degrees. Replace its edges independently by chains of geometric lengths on $\{1,2,\dots\}$ with success parameter $1-\mu$, and attach independent Poisson($\mu$) Galton-Watson trees at the resulting vertices. The kernel has
$$
 N=\Theta(ns^3),
$$
almost all degrees three, minimum degree three and bounded empirical exponential moment with high probability. These follow directly by the Poisson probabilities and second moments conditional on $\Lambda$, since $n\Lambda^3$ grows polynomially and the parity condition has probability bounded below. The maximum chain length is at most $P/s$ by a geometric tail bound, and every attached tree has height at most $P/s$ since the expected population in generation $k$ is $\mu^k$. The number of roots is at most polynomial with high probability.

Here one may use the pairing model for the kernel. We justify the transfer even interpreting the uniform multigraph in DKLP literally as uniform over labeled multigraphs of prescribed degrees. Under that uniform law, for distinct vertices $x,y$, the probability of multiplicity at least $k$ is at most $(C_4 d_xd_y/N)^k$, and the analogous loop bound at $x$ is $(C_4 d_x^2/N)^k$. Indeed for each graph with at least $k$ copies, remove one and another edge $uv$ on disjoint vertices, adding $xu,yv$ (or $xu,xv$ for a loop). There are order $N$ choices of distinct auxiliary edge types since an arbitrarily small fraction of stubs have degrees above a sufficiently large constant. Auxiliary loops are allowed. In reverse there are at most $O(d_xd_y)$ or $O(d_x^2)$ choices. Counting these switches successively gives the bounds. Thus total loops and total multiplicity beyond the first on nonloop pairs are tight by $\sum d_x^2=O(N)$ and $\max d_x=O(\log N)$. On bounded defect counts the pairing probabilities are comparable to uniform probabilities in the direction needed. Indeed the pairing law has density proportional to the reciprocal of the product of multiplicity factorials and $2^{\#\text{loops}}$, which is bounded below there before normalization and at most one everywhere. This proves the transfer for high probability statements.

Conditional on the graph at $p_+$, the labels on its open edges are independent uniforms in $[0,p_+]$. Thus we may mark the DKLP model in the same way. Contiguity is preserved by this step, since for any event one can apply contiguity to the conditional failure probability exceeding an arbitrary fixed positive threshold.

### 6.2. Percolation and resistance

For a fixed $u<C$, an edge of $K$ has all labels at most $(1+us)/n$ with probability
$$
 q_n(u)=\frac{(1-\mu)z}{1-\mu z}\longrightarrow
 q(u)=\frac{C}{2C-u},\qquad z=\frac{1+us}{1+Cs}.
$$
This is the geometric generating function. These level marks are independent over the kernel edges in the model, and are nested as $u$ increases. Thus $q(0)=1/2$ and $q(j)$ is arbitrarily close to one for $j$ large. In particular the percolation process has precisely the marginal and coupled laws used in Section 5. The levels need not be independent of the lengths.

Fix any sufficiently small $a>0$. Use the threshold $-a/2$ for the subcritical graph and $u_0=a$, $u_J=j$ for the first and last giant levels. Take a sufficiently fine finite partition between them, with one more level $u_{J+1}$ just above $j$ and below $C$. By Sections 5.1 and 5.2 the required component bounds hold, since increments spanning two consecutive gaps can be made uniformly small. The components are nested since each giant has order $N$ while the others are small. By Section 5.3 the full kernel off $A_J$ has only polylogarithmic components. We choose $j$ for this property before choosing the partition.

Condition (4) holds with high probability. Given a length at most $P/s$, each unit interval in $t_e$ has probability at most $s$ per microscopic edge. The maximum number in any one such interval with integer endpoints is at most $P$ simultaneously by binomial tails and a polynomial union bound, since $1/s$ is at most polynomial. Geometric summation from either end of a range gives (4).

We record a lower length bound that is independent of all tree choices. For any fixed $b>0$, with high probability every simple kernel path of at least $\log^2 n$ edges has at least half its edges of chain length at least $n^{-b}/s$. Indeed the probability of a shorter chain is at most $O(n^{-b})$, independently across edges given the kernel. There are at most $N P^l$ trial paths of $l$ edges. The binomial bound $2^l O(n^{-b})^{l/2}$ and summation suffice. All the above high probability statements transfer to the actual marked giant.

### 6.3. The full tree

The giant at $p_*$ lies in the giant at $p_+$ with high probability by the size and second-component estimates in Section 2.3. Its kernel has order $ns^3$ by DKLP applied at $p_*$, so its cycle rank is at least a constant times $ns^3$ by minimum kernel degree three. The intersection of the $p_*$ giant with the vertices of the top kernel is exactly $A_J$. To see this, in the top giant connectivity between kernel vertices at the earlier level uses fully open chains, and any cycle there also uses whole chains. An earlier component missing the top kernel has no cycle. One meeting only a small component of $K_{u_J}$ has cycle rank at most $P$ by the degree bound. These cannot account for the earlier giant. This also shows that all vertices of the subdivision of $E_0$ are in the earlier giant.

By Section 2.2, with failure probability at most $n^{-3}$ all tree paths between vertices of the earlier giant lie in the top giant. In particular we have the $\mathcal L$ of Section 3.1. Such paths between top kernel vertices follow full chains because the attached trees have just one root each. Any earlier giant vertex is within $P/s$ in the tree of $T[A_J]$. Indeed follow its tree path to a vertex in $A_J$. Before the first kernel vertex there is at most an attached-tree height and a partial chain. Then there are at most $P$ kernel edges before reaching $A_J$, by the size bound off $A_J$ in the full kernel. This proves the assertion even for vertices on chains only partially open at $p_*$.

Sections 3 and 4 therefore apply. For each required error choose $a$ sufficiently small, using $N\ge n^{\zeta/2}$ with high probability. By (6), the height estimates and (3),
$$
 D_n\le (P/s)(1+\sqrt N n^\epsilon).
$$
In the other direction the tree path of at least $\sqrt N n^{-\epsilon}$ kernel edges guaranteed by Section 4.4 has length at least $\sqrt N n^{-\epsilon-b}/(2s)$ by Section 6.2, taking $\epsilon<\zeta/8$. Since the errors are arbitrary, this proves (9). For $0<\gamma<1/3$ it gives exactly the middle line of (1), and it also proves the first line when $s=o(1)$ and $s=n^{-o(1)}$.

## 7. Endpoint regimes

### 7.1. The high endpoint

Suppose $\beta\ge n^{4/3+o(1)}$. For any fixed $0<\delta<1/3$ take $s=n^{-1/3+\delta}$, so $\beta s/n\ge\log n$ eventually. Use $p_*,p_+$ and their kernels as in Section 6. The unweighted graph and chain length estimates apply unchanged, since they use only $s$. The path confinement estimate between these levels still holds by the inequality on $\beta s/n$. The earlier giant meets at least $n^{3\delta}/P$ top kernel vertices by the same cycle rank argument. There are $O(n^{3\delta})$ top kernel edges. Thus (3), the height bound and the maximum chain length give
$$
 D_n\le P n^{3\delta}/s .
$$
For any fixed $b>0$, the number of chains shorter than $n^{-b}/s$ is at most $N n^{-b/2}$ with high probability, by expectation in the model and contiguity. Choose a top kernel vertex of the earlier giant not incident to any such chain and another distinct one in that giant. Their tree path remains in the top giant, so it must traverse a whole chain of length at least $n^{-b}/s$. Letting $\delta,b$ be arbitrarily small proves the last line of (1).

### 7.2. The low endpoint at bounded positive $s$

For $\beta\le n^{1+o(1)}$ it remains to consider subsequences along which $s=n\log n/\beta$ tends to a positive finite limit or infinity (set $s=\infty$ for $\beta=0$). This suffices by subsequence compactness. Suppose first $s\to s_0\in(0,\infty)$. Here there is no kernel reduction. Use the ordinary graph process up to $\lambda_{\rm top}/n$, where $\lambda_{\rm top}=\lambda_*+16s_0$ and $\lambda_*>1$ is a sufficiently large fixed constant. Take $K$ to be its giant with all chain lengths one. At $u_0=a$ the threshold is $(1+a s)/n$ and at $-a/2$ it is $(1-a s/2)/n$, a fixed distance on opposite sides of criticality after multiplying by $n$. Choose $a$ sufficiently small for positivity and the diameter estimate. Take $u_J=(\lambda_*-1)/s_0$ and choose the other levels as in Section 6.2. All threshold limits are fixed; in particular the last giant level has $n p\to\lambda_*$ and the final extra level fits below the top.

Sections 5.1 and 5.2 for independent edges give the component estimates, which persist on restriction to the top giant by nesting. Section 5.3 gives the terminal outside bound, choosing $\lambda_*$ large relative to $s_0$. The confinement event holds by Section 2.2 since $\beta(p_{\rm top}-p_J)\ge7\log n$ eventually. Thus (6) and the lower bound in Section 4.4 give exponent $1/2$ for $T[A_J]$. The last walk argument of Section 2.3 applies at this fixed supercritical limiting level and adds at most $P$ to the diameter. This proves the claim for this subsequence.

### 7.3. The low endpoint at diverging $s$

By [MSS, Theorem 1.1](https://arxiv.org/abs/2410.16830) we may assume $\beta\ge c_0 n/\log n$ for a fixed $c_0>0$. In particular $s=O(\log^2 n)$. When $s\to\infty$, take $\lambda=\sqrt{s}$ and let $A$ be the giant at $p=\lambda/n$. By Section 5.1 it has inverse polylogarithmic expansion. Its outside fraction is at most $e^{-\lambda/4}$ with high probability. Here is a direct check. By monotonicity from a sufficiently large fixed parameter, $|A|>n/2$ with high probability. The chance of a set of size $k\in[ne^{-\lambda/4},n/2]$ with no outgoing open edge is at most
$$
 \binom nk e^{-\lambda k/2}\le\exp((1-\lambda/4)k)
$$
for each $k$, giving the assertion by summation.

Keep all complete-graph edges with both ends in $A$. Condition on all other tree statuses. We show that the identified classes on $A$ have size at most $P$, and their internal tree connections have length at most $P$. Tree paths between $A$ vertices use only edges of $G_q$ for $q=(\lambda+7s)/n$ with high probability. Within $G_q$ delete all edges internal to $A$. Given the vertex set $A$ of size above $n/2$, the remaining graph is stochastically dominated by independent edges of probability $q$ on the remaining pairs. Indeed there was no cross edge at $p$, and the earlier outside graph is unrestricted. The remaining graph has only polylogarithmic components. To verify this, set $r=nq$ and use an exploration queue giving vertices of $A$ weight one and outside vertices weight $4r$. The expected new weight per tested vertex is at most $4r^2 e^{-\lambda/4}$ from a vertex of $A$, and $r+4r^2 e^{-\lambda/4}$ from an outside vertex. Each is at most half the removed weight eventually. With $\theta=1/(16r)$ the same binomial exponential estimate as in Section 5.2 gives conditional exponential moment of the net increment at most $e^{-\theta/4}$ (use $e^x-1\le 1.2x$ for $0\le x\le1/4$). Thus $O(r\log n)$ steps suffice simultaneously from every start. This proves both assertions about exterior connections.

The conditional network on the identified classes of $A$ has every cut of smaller size $k$ supported by at least $k/P$ edges of $G_p$, by pulling back the cut. In the original conductance scale these edges weigh at least
$$
 e^{-\beta p}=n^{-1/\sqrt s}.
$$
All original weighted degrees are at most $P$ with high probability. Indeed edges with $U_e\le 3\log n/\beta$ have binomial degrees of mean $O(\log^2 n)$, and the rest contribute at most $n^{-2}$ per vertex. Thus the contracted weighted degrees are at most $P$. Apply Section 2.1 to the conditional network directly, with no fast-edge step. Its size is at least $n/P$ and every exponent error is allowed. Lifting costs at most a polylogarithmic factor. Finally the range argument of Section 2.3 applies with outside components of size at most $P$ and $|A|>n/2$. This proves the remaining case of (1).

## Acknowledgments and scope

The accompanying Python script checks the exchange minor criterion and inequality (2) on a weighted complete graph of order five, and the exact conditional series law for a network with several possible exterior identifications. These are finite consistency checks.

The problem and the kernel heuristic are due to [Makowiec, Salvi and Sun](https://arxiv.org/abs/2410.16830). See also [Kúsz, *The diameter of random spanning trees interpolating between the UST and the MST of the complete graph*](https://arxiv.org/abs/2410.18269) for related results. The motivating [LeftToSolve target](https://lefttosolve.com/p/arxiv-2410.16830) uses exponent windows under the averaged Gibbs law. The conclusion here is on that scale. No limiting metric space or constant-order concentration at the interpolating power is asserted.
