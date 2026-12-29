# The redundant graph at the rigidity transition and the maximum likelihood threshold

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed proofs of Conjectures 2.4 and 2.5 and a negative answer to Question 2.6 of [Bernstein, Dewar, Gortler, Nixon, Sitharam and Theran](https://arxiv.org/abs/2108.02185). This is an ordinary mathematical manuscript, pending independent review.*

## 1. Results

Let $G=G(n,c/n)$ with $c>0$ fixed. Write $\operatorname{mlt}$ for the maximum likelihood threshold of the Gaussian graphical model and $\operatorname{gcr}$ for generic completion rank, in the conventions of [1]. A property holds with high probability if its probability tends to one.

**Theorem A.** With high probability
$$
 \operatorname{mlt}(G)=\operatorname{gcr}(G).
$$
Moreover, with high probability, if $\operatorname{gcr}(G)=d+2\ge4$, the graph of $d$-redundant edges, on their endpoints, is generically globally $d$-rigid.

Here an edge is $d$-redundant if it occurs in some circuit of the generic $d$-rigidity matroid. This is the stress definition in [1]. We prove a more precise result in any fixed dimension $d\ge2$. Let $C$ be the $(d+1)$-core. Call its vertices of degree $d+1$ in $C$ low, and the others high. Let $P$ be the union of those components of the graph induced by the low vertices that contain a cycle.

**Theorem B.** Fix $d\ge2$. With high probability, if $G$ is $d$-dependent, then

1. $C$ has linear size and is generically $d$-rigid.
2. The graph of $d$-redundant edges is exactly $C-P$, and is generically globally $d$-rigid.
3. $C$ has a generically vertex-redundantly $d$-rigid induced subgraph missing only a tight number of core vertices.

The assertions on dependence mean that the probability of dependence and failure of the conclusion tends to zero. For the tightness in part 3 the failure probability can be made arbitrarily small by choosing a sufficiently large constant bound, uniformly for all sufficiently large $n$.

In particular this determines the exact rank with high probability, including the critical case. With $v=|V(C)|$, $e=|E(C)|$ and $b_d=\binom{d+1}{2}$, for nonempty $C$ it is
$$
 \operatorname{rank}_d(G)=|E(G)|-e+\min(e,dv-b_d).
 \tag{1}
$$
For empty $C$ it is $|E(G)|$. The result also gives rigidity of the core extended by repeatedly adjoining vertices with at least $d$ neighbors already present, on dependence. This addresses questions in Section 7 of [Peled's work on the rigidity phase transition][2]. At the $d$-orientability threshold the probability of dependence tends to $1/2$. In the strictly supercritical regime the probability that **all** core edges are redundant has a nondegenerate limit, computed in Section 10.

### Proof outline

A large circuit makes the closure dense in a probabilistic sense. We pin a fixed number of vertices and study the velocities allowed by infinitesimal motions. When a positive fraction of the vertices are frozen, the velocities at a bounded random sample are asymptotically unconstrained relative to their individual spaces. This follows from stability under adding finitely many random edges. Exposing a new vertex gives a scalar equation for the frozen fraction. At the transition this equation alone is inconclusive. Exposing finite trees of vertices identifies a branching process on vertices of minimum redundant degree. A generic determinant identity forbids cycles there, ruling out the unstable solution of the scalar equation.

This gives almost complete closure on the core. Adding $o(\sqrt n)$ edges makes that conclusion robust under simultaneous tests of many deletion sets without changing the graph law by appreciable total variation. Subcriticality of the low vertices in the core then allows us to upgrade the approximate statement to exact vertex-redundant rigidity after a small pruning. Finally we analyze the pruned pieces.

### Related work and credit

Peled [2] proves the rigidity phase transition, including a near-spanning clique of the closure on the extended core for fixed $c>c_d$. The [earlier LeftToSolve reduction R1 by @dzako](https://github.com/lefttosolve2/open-math-agents/blob/main/reductions/arxiv-2108.02185.R1.lean) identifies the strategy of distinguishing a stable fixed point from an unstable one using excess edges on vertices of stressed degree $d+1$. The [associated reduction of its third hypothesis](https://github.com/lefttosolve2/open-math-agents/blob/main/reductions/arxiv-2108.02185.R1.H3.R1.lean) identifies propagation of stress ratios around a cycle. We credit those observations. Below we derive the limiting rooted tree law by pinning, exclude instability using the component identity and a global cycle obstruction, and give the deletion, pruning and restoration arguments for exact and global rigidity. The proof does not assume the unproved hypotheses of the earlier reductions.

## 2. Preliminaries

For a generic placement $p$ in $\mathbb R^d$, with coordinates algebraically independent over $\mathbb Q$, an infinitesimal motion is an assignment of velocities $u_i$ with
$$
 (p_i-p_j)\cdot(u_i-u_j)=0\quad(ij\in E).
$$
These linear equations are the rows of the rigidity matrix. Its rank, closure and circuits are generic. The closure $\operatorname{cl}(G)$ consists of all unordered pairs whose equations follow from the rows of $G$. A stress is a linear dependence of rows. Its coefficients $\omega_{ij}$ satisfy $\sum_j\omega_{ij}(p_j-p_i)=0$ at each vertex. The union of the supports of stresses is the redundant edge set. A single stress can be chosen nonzero on this whole set by avoiding a finite union of proper linear subspaces. Generic ranks of all the matrices used below are determined by minors over the rationals, so the relevant dimension and closure events do not depend on which generic coordinates we choose.

Every nonisolated vertex in the support of a stress has degree at least $d+1$ there by genericity. Thus all stresses live on $C$. This also holds for testing the closure of pairs within $C$, since adding a pair internal to $C$ does not change any step of peeling vertices outside $C$ of current degree at most $d$. In particular the rank contribution of edges outside the core is their number. The same peeling order works if some core vertices are deleted. The core is the unique largest induced subgraph of minimum degree at least $d+1$, allowing the empty graph.

A clique of at least $d+1$ vertices in the closure moves by a common infinitesimal Euclidean motion. This follows from the complete graph equations, first on an affine basis and then by the equations to that basis. A vertex with $d$ neighbors in such a clique in the closure joins it, by independence of the $d$ incident directions. We use generic infinitesimal rigidity equivalently to generic rigidity, and global rigidity to mean uniqueness up to isometry of a generic realization from its edge lengths. We use two results of [Tanigawa][3].

* A vertex-redundantly rigid graph, meaning that deletion of any one vertex leaves a rigid graph, is globally rigid (Theorem 4.3).
* If a vertex $x$ has degree greater than $d$, deletion of $x$ leaves a rigid graph, and filling in the clique on its neighbors after deletion gives a globally rigid graph, the original graph is globally rigid (Lemma 4.1).

### Random graph input

Write $\pi_j(\lambda)=\Pr(\operatorname{Pois}(\lambda)=j)$, $\psi_j=\sum_{i\ge j}\pi_i$. We use the notation of [2]. Write $\gamma_d$ for the $(d+1)$-core emergence threshold and $c_d>\gamma_d$ for the $d$-orientability threshold. For $c>\gamma_d$ let $a_+$ denote the larger positive solution of
$$
 a=\psi_d(ca),\qquad \lambda=c a_+.
 \tag{2}
$$
There are two positive roots, with derivative $c\pi_{d-1}(ca)$ greater than one at the smaller and less than one at the larger. Indeed $\lambda/\psi_d(\lambda)$ has a unique minimum $\gamma_d$, since $\psi_d(\lambda)/\pi_d(\lambda)$ increases strictly from 1 to infinity and $\lambda\psi_d'(\lambda)=d\pi_d(\lambda)$. By the core law [4, Theorem 1.2 and Remark 1.8],
$$
 v/n\to\psi_{d+1}(\lambda),\qquad
 2e/n\to \lambda\psi_d(\lambda),\qquad
 n_j/n\to\pi_j(\lambda)\quad (j\ge d+1)
 \tag{3}
$$
in probability, where $n_j$ is the number of degree-$j$ vertices in the core. The crossing of the limiting core edge density $e/v$ through $d$ occurs at $c_d$ [2]. We may restrict to $c>\gamma_d$ throughout the proof of Theorem B. For $c\le\gamma_d$, independence holds with high probability by [2, Theorem 1.1]. Alternatively, after proving (1) for $c>\gamma_d$, one can deduce independence for $c\le\gamma_d$ by monotonicity from any $c'$ strictly between $\gamma_d$ and $c_d$.

## 3. Stability and pinning

Write $N=\binom n2$, $D=|\operatorname{cl}(G)|/N$. We will repeatedly use the following simple facts for the binomial random graph.

* Adding $o(\sqrt n)$ uniformly chosen missing edges changes its law by $o(1)$ in total variation. Indeed, given the number of edges the graph is uniform, and a shift by $s$ changes a binomial law by at most $s$ times its largest atom by unimodality. That atom is $O(n^{-1/2})$. We may ignore the negligible event of too few missing edges. For a fixed number of additions one may use independent uniform endpoints instead, with repeats, loops or previously present edges having probability $o(1)$.
* Isolating a uniformly chosen fixed number of vertices also changes the graph law by $o(1)$ in total variation when the chosen vertices are forgotten. For a fixed choice this is conditioning on their isolation. Averaging gives likelihood ratio the number of ordered tuples of isolated vertices divided by its mean. This tends to one in $L^1$ by the second moment, since the isolation probability of any fixed $h$ vertices tends to $e^{-ch}$.
* Planting a fixed forest on distinct uniform vertices, by forcing its edges present, likewise costs $o(1)$ in total variation after forgetting the vertices. The likelihood ratio is the number of labeled injections of the forest divided by its mean. Overlapping copies sharing $b>0$ vertices and $j$ edges contribute $O(n^{j-b})$ of the squared mean for each overlap type, with $j\le b-1$. The same conclusion holds for any fixed forest with isolated vertices.

In particular a bounded monotone graph statistic changes by $o(1)$ in $L^1$ in these monotone couplings. This applies also with independent auxiliary random labels. We will use both endpoints of a coupling where one graph isolates an ordered random tuple and the other plants a tree on that tuple. Edges from the tuple to other vertices are resampled with their ordinary probabilities. The graph with the tuple isolated is a subgraph of the final graph and both marginal laws are as above. The labels of the tuple itself are forgotten when applying the total variation bounds.

Choose $T$, an ordered sample of $d+1$ distinct vertices, independently. Pin it by setting their velocities to zero. Let $U$ be the vector space of these pinned motions and $U_i$ its projection onto the velocity at $i$. Put
$$
 A=\{i:U_i=0\},\qquad a=|A|/n,\qquad
 Q=\frac1n\sum_i\dim U_i,\qquad
 B=\{T\text{ is a clique in }\operatorname{cl}(G)\}.
$$
All are generic. The variables $a,{\bf1}_B$ are increasing and $Q$ is decreasing under edge addition. On $B$ the set $A$ is a clique in the closure, since the motion of $T$ can be subtracted. Every closure clique containing $T$ lies in $A$.

**Lemma 1 (projections on a random sample).** For any fixed $h$ and $\eta>0$, with probability $1-o(1)$ either $a<\eta$ or at $h$ independent uniform vertices $i_1,\ldots,i_h$ the joint velocity projection of $U$ equals
$$
 U_{i_1}\times\cdots\times U_{i_h}.
 \tag{4}
$$

*Proof.* Failure at distinct vertices means that for some $j$ the projection at $i_j$ shrinks when the other $h-1$ velocities are set to zero. Otherwise the joint image contains every coordinate subspace and hence the product. Fix $j$. From each of the other sampled vertices add $d$ edges to independently uniform endpoints. In expectation the drop in $Q$ is $o(1)$. For this last assertion one must account for the common center of each group of edges. They form a fixed disjoint union of stars except with probability $o(1)$, so the forest planting observation applies. Since $i_j$ is independent of these additions, its expected projection dimension drop is $o(1)$. But given the original graph, pins and sampled vertices with $a\ge\eta$, with probability bounded below all new endpoints are distinct frozen vertices outside the sample. The $d$ independent directions then force each of the other sampled velocities to zero. A defective projection at $j$ loses at least one dimension on this event. Summing over $j$ proves the lemma. $\square$

**Lemma 2 (access to pins).** For any $\epsilon>0$ there is $\eta>0$ such that, with limiting upper probability of exceptions at most $\epsilon$, whenever $G$ is $d$-dependent there exists a clique in its closure of size at least $\eta n$.

*Proof.* With high probability every circuit has at least $\delta n$ edges for a constant $\delta>0$. Indeed its minimum degree on its vertices is at least $d+1\ge3$. The expected number of sets of $s$ vertices spanning at least $\lceil3s/2\rceil$ edges is at most $(C\sqrt{s/n})^s$ for $s$ small compared with $n$, by choosing the vertices and edges. Sum for $s\le\delta n$, taking $\delta$ small.

Let $R$ be the graph of redundant edges and $p=c/n$. For a specified pair, on the event that its equation follows from the other edges, its presence is independent of that event and does not affect $D$. Thus
$$
 \mathbb E[|E(R)|{\bf1}_{D\le u}]
 =p\,\mathbb E[(ND-\#\{\text{present nonredundant edges}\}){\bf1}_{D\le u}]
 \le pNu .
$$
Consequently the probability of dependence and $D\le u$ is at most $O(u)+o(1)$.

A closure of density at least fixed $u>0$ contains a linear clique. Here are details to avoid assuming that dense graphs in general have large cliques. Take $s=\binom{d+2}{2}$ vertices with a common neighborhood of size at least $\eta n$, by averaging $\binom{\deg(i)}s$. The complete bipartite framework on these parts is rigid. To see this, call their positions $x_i,y_j$, with velocities $v_i,w_j$. The equations say
$$
 y_j\cdot v_i-x_i\cdot v_i=y_j\cdot w_j-x_i\cdot w_j .
$$
Using $d+1$ affinely independent $y_j$ shows $v_i=Lx_i+b$ and $x_i\cdot v_i$ is affine in $x_i$. Thus a polynomial of degree at most two with quadratic part $x\cdot Lx$ vanishes on $s$ generic points. It is identically zero by quadratic interpolation (use $0,e_i,2e_i,e_i+e_j$ for $i<j$ as a test configuration). Hence $L$ is skew-symmetric, and after subtracting this trivial motion all $w_j$ vanish as well. Therefore this bipartite subgraph of the closure forces a clique there. $\square$

## 4. Exposing a vertex and a tree

All expectations in this section include the random pins. We test against
$$
 W={\bf1}_B f(a)
$$
for continuous $f$ on $[0,1]$ vanishing in a neighborhood of zero. Under the couplings of Section 3 changing the graph by isolating a bounded tuple or planting a fixed tree, $W$ changes by $o(1)$ in $L^1$. This follows from monotonicity of the separate variables and uniform continuity. For the graph with the tuple isolated, Lemma 1 applies to any bounded uniform sample from its complement. Indeed after forgetting the tuple the marginal law is close in total variation, and sampling from the complement instead of all vertices costs $O(1/n)$ per draw. We can ignore the probability $O(1/n)$ that a pin belongs to the tuple.

Expose first the graph outside one uniformly chosen vertex $x$, leaving $x$ isolated. Index the quantities of that graph by a subscript 0. Its pinned motion space on the old vertices can be taken over their own coordinate field, independently of the generic position of $x$. The neighbors of $x$ are a uniform sample conditional on their number, which is tight. By (4), on the range relevant to $W_0$ their velocity spaces form a direct product with error probability $o(1)$, first truncating the sample at a fixed large constant and then removing the truncation. Every neighbor $j$ outside $A_0$ can provide any scalar $(p_x-p_j)\cdot u_j$ since its projection is nonzero and $p_x$ is generic over the old coordinates. Thus only the frozen neighbors constrain $u_x$. It is forced to vanish exactly when there are at least $d$ of them. Exposing the edges to $x$ and using stability of $W$ gives
$$
 \mathbb E[W(a-\psi_d(ca))]=o(1).
 \tag{5}
$$
Indeed the left expectation of $Wa$ counts $x\in A$, and for the graph with $x$ isolated the binomial number of its future neighbors in $A_0$ has the stated Poisson approximation uniformly in $a_0$. The final graph has the ordinary law. Similarly if there are at least $d+1$ frozen neighbors and $B_0$ holds, then $x$ is in $A$ and in $C$. Each edge to such a neighbor is redundant since $d$ other directions already pin $x$ and the old frozen set moves rigidly. Thus for $f\ge0$,
$$
 \mathbb E[W |A\cap V(C)|/n]\ge\mathbb E[W\psi_{d+1}(ca)]-o(1).
 \tag{6}
$$

Let $F$ be the graph induced **in $R$** by vertices of redundant degree exactly $d+1$. We omit isolated vertices of $R$ before applying this definition. Let $J$ be any fixed labeled tree on $h\ge1$ vertices, allowing the single vertex, of maximum degree at most $d+1$. Write $I(J,F)$ for the number of injective adjacency-preserving maps, counting labels separately. Then
$$
 \mathbb E[W I(J,F)/n]
 =\mathbb E\left[W c^{h-1}\prod_{i\in V(J)}
       \pi_{d+1-\deg_J(i)}(ca)\right]+o(1).
 \tag{7}
$$

To prove this, sum over ordered distinct tuples. Factoring out $(n)_h p^{h-1}/n\to c^{h-1}$ leaves the probability test with $J$ planted, weighted by $W$. Replace $W$ by $W_0$ from isolating the tuple. Apart from $o(1)$ errors there are no extra edges within the tuple and all its outside neighbors are distinct, with their joint projection the product by Lemma 1 on the range relevant to the weight. Let $b_i$ count the outside neighbors of $i$ in $A_0$. These are conditionally independent binomial counts before discarding the negligible collisions.

No edge to a nonfrozen outside neighbor can carry stress in the enlarged graph. Indeed an old pinned motion can change just its scalar equation among all new rows, leaving the tuple motion zero, by the product property and genericity. So if the tuple realizes $J$ in $F$ then necessarily $b_i+\deg_J(i)\ge d+1$ at every vertex. Conversely under these inequalities every tree edge and every edge to a frozen neighbor is redundant on $B_0$. Even if one of these edges is deleted the whole tree is pinned to $A_0$. For an external deletion root the tree at its affected vertex. For an internal deletion root each resulting part at the cut endpoint. Working from the leaves inward, each vertex has at least $d$ already fixed neighbors, counting its children and remaining frozen external neighbors. Here $T$ lies outside the tree, and every motion of the old graph can be normalized to vanish there because of $B_0$. Thus a deleted edge equation follows from the others. Consequently the required event is exactly $b_i=d+1-\deg_J(i)$ for all $i$, on the good event with nonzero weight. Taking Poisson probabilities and transferring the weight and parameter back proves (7).

## 5. The cycle obstruction and selection of the large root

**Lemma 3.** With high probability $F$ is a forest.

*Proof.* Use a stress nonzero on all of $R$. If $F$ has a cycle, take a shortest one, of length $s$, indexed cyclically. There is no chord in $R$. Write $D_i$ for the $d-1$ neighbors of the $i$th cycle vertex in $R$ off the cycle. At this vertex the $d+1$ incident stress coefficients are proportional to the signed maximal minors of the incident direction matrix. Let $[S]$ be the signed affine volume determinant on a set of $d+1$ generic vertices in any fixed order. Taking ratios of the coefficients of consecutive cycle edges and multiplying around the cycle yields
$$
 \prod_i [D_i\cup\{i-1,i\}]
 =\pm\prod_i[D_i\cup\{i,i+1\}].
 \tag{8}
$$
It is a polynomial identity by genericity. Each determinant is irreducible over $\mathbb Q$ by subtracting one point from the others in an invertible linear coordinate change and using irreducibility of the generic square determinant. For the latter, multihomogeneity of degree one in each row and column forces any factorization to partition the rows and columns between the factors, inconsistent with the presence of all permutation monomials unless one factor is constant. Distinct vertex sets give nonassociate polynomials since every point occurs. Thus each factor on the left must equal up to sign the one on the right with the same pair of cycle vertices, forcing $D_i=D_{i-1}$. The probability of any such configuration is at most
$$
 \sum_{s=3}^n n^{s+d-1}(c/n)^{ds}=o(1),
$$
since there must be $s$ cycle edges and $s(d-1)$ edges to a common outside set. $\square$

We now prove that whenever the pins give a positive macroscopic fraction and $B$ holds, the smaller root of (2) is asymptotically excluded. Pass to any subsequential weak limit of the finite measures
$$
 \nu_n(E)=\Pr(B,\ a\in E).
$$
By (5) the limit on $(0,1]$ is supported on the two roots. Suppose it charges the smaller root $a_-$. Take a continuous $0\le f\le1$ equal to one there and supported away from zero and $a_+$. Tilt the graph and pins by $W/\mathbb E W$, with denominator bounded away from zero on this subsequence. Under this tilt $a$ tends in probability to $a_-$. Set
$$
 \mu=ca_-,\qquad b=\pi_{d+1}(\mu)>0,\qquad
 q=\pi_d(\mu)/a_-,\qquad D_0=d+1 .
$$
By (7), $\mathbb E_{\rm tilt}|V(F)|/n\to b$. Under the law weighting each outcome by its vertex count in $F$ and rooting uniformly there, the random rooted graph converges locally to the tree in which the root has $\operatorname{Bin}(D_0,q)$ children and all other vertices independently have $\operatorname{Bin}(d,q)$ children.

Here are details justifying this implication. Divide (7) by the tilted expected vertex fraction. For a rooted test tree $J$ the limiting expected number of root-preserving injections is
$$
 \frac{c^{h-1}}b\prod_i\pi_{D_0-\deg_J(i)}(\mu)
 = (D_0)_{\deg_J(o)}
   \prod_{i\ne o}(d)_{\deg_J(i)-1}\,q^{h-1},
 \tag{9}
$$
where $(x)_j$ is the falling factorial. Use $\sum_i\deg_J(i)=2h-2$ and $cD_0 b/\mu^2=q$. This is exactly the expectation on the stated branching tree. The graphs have bounded degree and are forests with probability tending to one, also under both tilts since the normalizing constants are bounded below. For any fixed radius the finitely many possible rooted tree balls are distinguished in distribution by these expectations. Indeed for test trees of that radius or less the injection counts depend only on the ball. The matrix against the possible balls is triangular by size with nonzero diagonal, since an injection between equal-size rooted trees is an isomorphism.

This limit is incompatible with the forest identity. For a uniform root $o$ under vertex weighting,
$$
 \mathbb E_{\rm root}\left[\frac1{|\mathcal C(o)|}\right]
 =1-\tfrac12\mathbb E_{\rm root}\deg(o)+o(1),
 \tag{10}
$$
where $\mathcal C(o)$ is its component. This is the identity components equals vertices minus edges for forests, with bounded error on the exceptional graphs. The reciprocal of size, taken as zero at infinity, passes to the limit by truncating to components of at most $K$ vertices with uniform error at most $1/K$.

But $dq=c\pi_{d-1}(\mu)>1$ at the smaller root. Let $u<1$ be the extinction probability of the nonroot process, so $u=(1-q+qu)^d$, and put $w=1-q+qu$. If $x=x(t)$ is the nonroot total progeny generating function on finite outcomes, then $x=t(1-q+qx)^d$, and the root generating function is $t(1-q+qx)^{d+1}$. Therefore the limiting left side of (10) is
$$
 \int_0^1(1-q+q x(t))^{d+1}\,dt
 =uw-\tfrac12(d+1)q u^2,
$$
by integration by parts using the equation for $x$. This strictly exceeds $1-(d+1)q/2$, the limiting right side. Indeed $u=w^d$, $q(1-u)=1-w$, and
$$
 1-w^{d+1}=(d+1)\int_w^1 t^d\,dt
 <(d+1)(1-w)(1+u)/2
$$
by strict convexity. This contradiction rules out any mass at $a_-$.

It follows that for each fixed $\eta>0$, on $B\cap\{a\ge\eta\}$ we have $a=a_++o_{\Pr}(1)$ in the sense of a joint event. Also
$$
 \Pr\big(B,\ a\ge\eta,\ |V(C)\setminus A|>\epsilon n\big)\to0
 \quad(\epsilon>0)
 \tag{11}
$$
by (6) and (3), using a continuous cutoff equal to one on $[\eta,1]$ and zero near zero. In fact the upper bound for the weighted expected missing fraction tends to zero on every subsequence. By Lemma 2, except for arbitrarily small probability, dependence gives a clique of size at least $\eta n$ in the closure for some fixed $\eta>0$. Given the graph, the independent pins land in such a clique with probability bounded below by a positive constant depending on $\eta,d$, and the resulting $A$ includes it. If no closure clique covers all but $\epsilon n$ vertices of $C$, these pins violate (11). Hence
$$
 \Pr\big(G\text{ dependent and no closure clique covers all but }
            \epsilon n\text{ of }C\big)\to0 .
 \tag{12}
$$

## 6. Resilience of almost complete closure

We strengthen (12) to hold simultaneously after deleting any set $S$ of at most $n^{1/8}+1$ vertices. More precisely, with high probability on dependence, the closure of $C-S$ contains a clique missing $o(n)$ of the core vertices, uniformly in $S$. As throughout, an $o(n)$ statement in probability can be read with any fixed positive tolerance times $n$.

Start with the original graph $G_0$ and add $\lfloor n^{1/3}\rfloor$ uniformly sampled missing edges to obtain $G_1$. Its marginal law is within $o(1)$ in total variation of the original, by Section 3. Dependence is increasing, so the event that $G_1$ is dependent but $G_0$ is independent has probability $o(1)$. The two cores are nested and differ by $o_{\Pr}(n)$ vertices by (3).

On dependence of $G_0$ take a clique $K$ in its closure lying in its core and missing only $o(n)$ core vertices as in (12), intersecting the clique with the core if necessary. Fix $S$. After deleting $S$ from $G_0$, adding all pairs of $K-S$ increases rank by at most the number of edges lost, at most $O(n^{1/8}\log n)$ with high probability uniformly, since the original maximum degree is at most $\log n$ with high probability. Indeed before deletion all these pairs were spanned, and removing $r$ rows costs at most $r$ dimensions. Keep isolated coordinates for deleted vertices in this comparison.

During the additions ignore edges incident to $S$. The remaining rank increment needed for the pairs of $K-S$ never increases, and falls by one on adding any of those pairs still outside the closure. While at least $\epsilon n^2$ such pairs remain, each addition has conditional probability at least $\epsilon$ to make such a decrease, since none of these pairs has yet been selected. For fixed $\epsilon>0$ the probability that this condition persists to the end is $\exp(-\Omega_\epsilon(n^{1/3}))$ by binomial comparison. This beats a union bound over $\exp(O(n^{1/8}\log n))$ choices of $S$. Therefore $K-S$ is missing only $o(n^2)$ closure pairs uniformly after the additions.

On a linear-size vertex set with $o(n^2)$ missing pairs one can discard $o(n)$ vertices to obtain minimum degree within $o(n)$ of the order. Pick a clique on $d+1$ vertices greedily. All but $o(n)$ vertices are common neighbors and join it in the closure. This gives the desired near-full clique in the closure of $G_1-S$. Its pairs within the new core are in the closure of the new core minus $S$ by the peeling observation. The conclusion now concerns $G_1$ alone and transfers by total variation.

## 7. Small subgraphs of the core

Here and below degrees and the words low and high refer to the original core before any pruning. By (3), with $M=2e$, we have
$$
 \frac{\sum_{\rm low}\deg(i)(\deg(i)-1)}{M}
 \longrightarrow \rho=\frac{d\pi_d(\lambda)}{a_+}
 =c\pi_{d-1}(\lambda)<1 .
 \tag{13}
$$
We need the following consequences, including control of very small exceptional pieces. The excess of a connected graph is its number of edges minus its number of vertices.

**Lemma 4.** For some $\delta>0$, with high probability there is no connected subgraph on $s\le\delta n$ core vertices of excess $j\ge1$ having at most one vertex of internal degree one and at most $3j+6$ high vertices. In addition the sum of the orders of all connected unicyclic subgraphs with at most one leaf and at most two high vertices is tight.

*Proof.* Conditional on the core vertices and their internal degrees $k_i$, its graph is uniform simple with those degrees. Indeed the event that all outside vertices peel depends only on edges other than those internal to the given core with its minimum degree assured. Use the configuration model on the core and condition on simplicity. Work on degree sequences with $M\asymp n$, ratio in (13) at most a fixed $\rho_0<1$, and $\sum_i 2^{k_i}\le Cn$. The last bound holds with high probability for a fixed sufficiently large $C$, by bounding with the original degrees. For those degrees each exponential has bounded second moment, and covariances at different vertices are $O(1/n)$ by conditioning on the shared edge. These bounds also imply a positive uniform lower bound on the simplicity probability by the configuration model simplicity criterion [5]. A direct moment justification is given in Section 10.

For a connected subgraph as in the first assertion, with $s$ vertices and $s+j$ edges, specify internal degrees $\ell_i\ge1$. Their sum is $2(s+j)$. Since there is at most one leaf,
$$
 \sum_{\ell_i\ge3}(\ell_i-2)\le 2j+1 .
$$
Mark as exceptional the vertices that are high or have internal degree different from two. There are at most $5j+8$ of these, and the sum of their internal degrees is at most $12j+17$. The same bounds apply with $j=0$ to the unicyclic subgraphs under consideration. For a nonexceptional position the sum of choices of vertex and two stubs is at most $\rho_0 M/2$. For any exceptional position of internal degree $\ell$, the sum of choices is at most $\sum_i\binom{k_i}{\ell}\le Cn$.

Count ordered vertices, divide by $s!$, and allow repeated choices in upper bounds on the stub selection sums. For distinct selected stubs the probability they are paired internally is
$$
 \frac{(2(s+j)-1)!!}{(M-1)(M-3)\cdots(M-2(s+j)+1)} .
$$
Counting arbitrary internal pairings upper bounds the connected case. Fix $\tau>0$ small with $r=\rho_0/(1-\tau)<1$. Provided $2(s+j)\le \tau M$, the denominator is at least $((1-\tau)M)^{s+j}$. Using $(2s-1)!!/s!\le2^s$ and bounding the extra $j$ factors by $(2(s+j))^j$ shows that for any specified exceptional positions and internal degrees the expected count is at most
$$
 r^s C_1^{j+1}\big((s+j)/n\big)^j .
$$
Indeed replacing $\rho_0 M/2$ by $Cn$ costs a constant per exceptional position. The number of assignments is at most
$$
 C_2^{j+1}\sum_{i\le 5j+8}\binom{s}{i}
 \le C_3^{j+1}(1+\kappa)^s
$$
for any fixed $0<\kappa<1$, by the composition bound for the sum of exceptional degrees and the binomial theorem. Take $\kappa$ small so $r'=r(1+\kappa)<1$. For $s\le\delta n$ we may assume $s+j\le\delta' n$ for arbitrarily small fixed $\delta'>0$ by taking $\delta$ small enough, since the sum of the $s$ largest degrees is at most $(s\sum k_i^2)^{1/2}$. Thus all the denominator bounds apply and we get the summable majorant
$$
 C_4(r')^s \big(C_4(s+j)/n\big)^j\le C_4(r')^s 2^{-j}.
$$
For $j\ge1$ the sum tends to zero by dominated convergence. For $j=0$ even the sum weighted by $s$ is bounded.

For clarity the restriction on $s$ in the unicyclic assertion can be removed. Any longer cycle or path with at most two high vertices would contain a path of length $\lfloor\delta n/4\rfloor$ with at most two high vertices. The same count for a path on $s$ vertices uses two leaves, at most four exceptional positions and $s-1$ pairs, and is bounded by $C n(s+1)^4 r^s$ when $2s\le\tau M$. This tends to zero at that length. A connected unicyclic graph with at most one leaf consists of a cycle and at most one attached path, so a subgraph of order greater than $\delta n$ forces such a path. Conditioning on simplicity completes the proof. $\square$

## 8. Pruning and the exact rigid bulk

Mark all cycles in $C$ with at most one high vertex. Delete their vertices and also every vertex reachable from one of these cycles by a path whose vertices after the starting cycle vertex are all low. Let $Z$ be the deleted set and $H=C-Z$. By the second assertion of Lemma 4, $|Z|=O_{\Pr}(1)$, since each deleted vertex belongs to a marked cycle with at most a single path attached. With high probability the components induced by $Z$ are unicyclic, each with exactly one marked cycle and with no high vertex off that cycle. Indeed two distinct marked cycles meeting or joined by a path with only low internal vertices give a connected positive-excess graph with at most two high vertices and no leaves. Its order is at most $|Z|$, contradicting Lemma 4. Extra edges making a second cycle within the part reached from one marked cycle are likewise excluded. No vertex outside $Z$ can be adjacent to two vertices of the same deleted component, since adjoining those two edges and that vertex gives the same contradiction. Finally no low vertex outside $Z$ is adjacent to $Z$ by construction.

We claim that with high probability on dependence $H-x$ is rigid for every $x\in H$. By Section 6 it has a clique in its closure missing $o(n)$ vertices, simultaneously for every $x$, since $|Z|+1\le\log^2 n$ with high probability. Enlarge the clique while possible by adjoining vertices with at least $d$ neighbors in it. Suppose a nonempty set $U$ remains, taking one connected component of the remainder. Every vertex in $U$ has at most $d-1$ neighbors in the enlarged clique. Thus within $U\cup Z\cup\{x\}$ each has degree at least two, or at least three if high.

Build a connected graph $J$ consisting of $U$ with its edges, $x$ if adjacent to $U$ with all its edges to $U$, and every component of $C[Z]$ adjacent to $U$ with all its edges to $U$. In each included deleted component retain the cycle and just the paths necessary to join its incident links from $U$ to the cycle. This trimming keeps the stated degrees on $U$ and leaves no leaf except possibly $x$. Its order is $o(n)$. Put $j=|E(J)|-|V(J)|$. We have $j\ge0$, since a tree of order at least two has two leaves and a singleton cannot meet the degrees in $U$. At most $2j+1$ vertices in $U$ are high by the sum of degrees. There are at most $j+1$ included deleted components by the cycle rank, each with at most one high vertex. Including $x$ gives at most $3j+3$ high vertices. Lemma 4 rules out $j\ge1$.

If $j=0$, $J$ is a cycle possibly with a single tail ending at $x$. In the case of a tail its attachment is the unique degree-three vertex. If the cycle is disjoint from $Z$, it has at most one high vertex, since a high vertex in $U$ needs degree at least three and $x$ can lie on the cycle only when there is no tail. This cycle would have been deleted. If the cycle is in $Z$, all vertices in $U$ lie on the tail, have degree two in $J$, and are therefore low. They too would have been deleted. Both cases are impossible. Thus $H-x$ is rigid. The same argument with any connected component of a nonempty set of size at most $\delta n/2$ in $H-x$ shows that such a set has a vertex with at least $d$ neighbors outside it in $H-x$. Indeed only this failure and the bound $|U|+|Z|+1\le\delta n$ were used in constructing the contradiction. By [3, Theorem 4.3], $H$ is globally rigid. It has linear order by (3).

## 9. Restoring the deleted pieces

We detail the deterministic attachment argument. The base graph $H$ is globally rigid and its motion can be subtracted in infinitesimal arguments. Call neighbors in the base anchors. For each single removed piece all external edges go to distinct anchors. The following operations are performed on one piece at a time, so sharing anchors between different pieces is harmless.

**Pinned cycles.** A cycle with $d-1$ distinct anchors at each vertex, all anchors distinct across the cycle, is infinitesimally fixed relative to the base. There are $d$ equations per new vertex on average, counting a cycle edge once. If this square pinned matrix had dependent rows, at a vertex with a nonzero coefficient all $d+1$ incident coefficients would be nonzero by genericity. This propagates around the cycle and gives (8) with the anchor sets as $D_i$. That identity is impossible for the distinct sets here. Thus the matrix has full rank.

**Trees.** A tree of new vertices of total degrees at least $d+1$ including their anchors, with distinct anchors throughout, attaches globally rigidly. For a singleton this follows by distances to $d+1$ generic points. Otherwise take a leaf $v$. Deleting it leaves a rigid graph, since we can root the remaining tree at its neighbor and add vertices from leaves inward with at least $d$ known neighbors each, including at the root which lost one edge. In the filled graph of [3, Lemma 4.1], give its neighbor one fresh anchor drawn from those of $v$, ignoring all other added edges. This restores the degree condition and preserves distinctness. Induction and the lemma prove the assertion.

**Unicyclic pieces with one high vertex.** The high vertex $z$ lies on the cycle. We use only the lower bound $d+2$ on its total degree. All other total degrees are $d+1$. We show that such a piece attaches globally rigidly.

If there is a leaf $v$ off the cycle, its deletion leaves a rigid graph. To verify this, add all remaining off-cycle vertices from leaves inward except for the path from the former neighbor of $v$ up to the cycle. More precisely, leave this path unresolved up to and including its cycle attachment $y$, and first fix all off-cycle branches not on the path by working toward their roots. For the cycle, each low vertex now has $d-1$ fixed neighbors outside the cycle, and $z$ has at least $d$, subject to the loss of one at $y$. These fixed neighbors are distinct because the off-cycle branches are trees attached separately and the original anchors are distinct. If $y=z$, every cycle vertex still has at least $d-1$ fixed neighbors, so the pinned cycle argument applies. If $y\ne z$, start with $z$ and propagate in both directions to $y$, which is fixed last using its two cycle neighbors and $d-2$ others. Now move down the unresolved path, with at least $d$ fixed neighbors at each step. This proves rigidity after deleting $v$. Filling its neighbors allows us to transfer one of its anchors to its former neighbor as in the tree case. By induction on the number of off-cycle vertices, [3, Lemma 4.1] reduces to the bare cycle.

On the bare cycle remove a low neighbor $v$ of $z$. The remainder is rigid by starting at $z$ with $d$ anchors and proceeding along the path. In the neighbor fill, an anchor of $v$ can be given to both $z$ and the other cycle neighbor $w$ of $v$, since $d-1\ge1$. Thus $z$ has at least $d+1$ anchors and can be absorbed into the globally rigid base. The remaining path is a tree with total degrees at least $d+1$ and distinct anchors, counting $z$ as an anchor at the end next to it. This includes the triangle case, where the remaining path is just $w$. Apply the tree result and [3, Lemma 4.1]. This proves the assertion.

**All-low pieces.** Off-cycle branches can be fixed from leaves inward with $d$ fixed neighbors at every step, and the cycle is fixed by the pinned cycle argument. But no edge incident to this piece can be redundant. If one were, recall that the support of every stress is contained in $C$. At each low vertex touched by the redundant graph every incident core edge must then be redundant. Propagation through the piece produces a cycle in $F$, contradicting Lemma 3.

The all-low pieces are exactly the components defining $P$. Indeed each cycle of low vertices was marked and all low vertices connected to it by low paths were included. Restoring just the pieces containing a high vertex therefore gives the globally rigid graph $C-P$. By Hendrickson's necessary condition [3, Theorem 1.2], every edge of this graph of linear order is redundant. Restoring the remaining pieces gives rigidity of $C$ itself. This proves Theorem B and (1).

## 10. Consequences

### The critical case

For $c=c_d$ the limiting core density is $d$. The centered vector of core vertex and edge counts, divided by $\sqrt n$, converges to a centered normal vector with nonsingular covariance by [4, Theorem 1.2], since $c_d>\gamma_d$. Hence $(e-dv)/\sqrt n$ has a centered nondegenerate normal limit. By (1), dependence is, up to an event of probability $o(1)$, precisely $e>dv-b_d$. Its probability tends to $1/2$.

The argument also works without change when $c$ is replaced by $c_n\to c_d$, since all the closure and tree tests have the same limits, as do the degree proportions. For the latter one can also use monotone coupling between fixed parameters $c_d\pm\epsilon$: the number of vertices with core degree at least $j$ is monotone, and the limits at the two endpoints converge to the same value as $\epsilon\to0$. For $c_n=c_d+t/\sqrt n$ write $\sigma^2$ for the variance of $Z_e-dZ_v$ in [4, Theorem 1.2] for this binomial model at $c_d$. Then
$$
 \Pr(G\text{ is }d\text{-dependent})\longrightarrow
 \Phi\left(\frac{a_+(c_d)^2}{2\sigma}t\right),
 \tag{14}
$$
where $\Phi$ is the standard normal distribution function. Indeed the limiting excess per vertex of the host is $\lambda\psi_d(\lambda)/2-d\psi_{d+1}(\lambda)$. Its derivative in $\lambda$ is $(\psi_d(\lambda)-\lambda\pi_{d-1}(\lambda))/2$. Divide by the derivative of $\lambda/\psi_d(\lambda)$ to get $a_+^2/2$ as the derivative in $c$. This gives the shift in the normal limit.

### The probability that the redundant graph is the whole core

For $c>c_d$, (3) forces dependence with high probability. From Theorem B the limiting probability of $R=C$ is
$$
 \exp\left(-\sum_{s=3}^\infty\frac{\rho^s}{2s}\right)\in(0,1).
 \tag{15}
$$
Here is the counting justification. Conditional on the core degrees, in the pairing model the number of all-low cycles of any fixed length $s\ge3$ has expectation
$$
 \frac{(n_{d+1})_s ((d+1)d)^s}
 {2s(M-1)(M-3)\cdots(M-2s+1)}\longrightarrow \frac{\rho^s}{2s}.
$$
For each fixed collection of lengths the counts converge jointly to independent Poisson variables with these means, also jointly with the numbers of loops and unordered pairs of parallel edges, these last two counts taken on all vertices. To verify this, pass to a subsequence where $\sum k_i(k_i-1)/M$ converges to $\beta$, possible by the degree bounds. The loop and parallel-pair means tend respectively to $\beta/2$ and $\beta^2/4$ by choosing two stubs or two stubs at each of two vertices and pairing across. In joint factorial moments, disjoint cycles give the products of the means. Restrictions to distinct vertices lose $o(1)$ in these products since all fixed degree power sums are $O(n)$. A union of distinct cycles overlapping at a vertex has more edges than vertices in at least one component, counting loops and double edges as cycles of lengths one and two. Each such fixed union contributes $O(n^{v'-e'})$ for $v'$ vertices and $e'$ edges, by the same power sums and pairing probabilities. Only finitely many patterns occur at each moment order. This proves the Poisson limits and gives the positive simplicity probability used in Lemma 4, uniformly by subsequences. Conditioning on simplicity preserves the limiting all-low cycle counts. Long all-low cycles are negligible by the summable unicyclic bound and long path estimate in Lemma 4. This proves (15).

### The statistical thresholds

By [1, Theorems 1.5, 1.11, 1.18 and 1.19] we use the following facts.

* $\operatorname{mlt}\le\operatorname{gcr}$, and $\operatorname{gcr}$ is one plus the least dimension of generic independence.
* A globally $d$-rigid subgraph on at least $d+2$ vertices gives $\operatorname{mlt}\ge d+2$.
* Equality holds for $\operatorname{gcr}\le3$.

Only finitely many dimensions need be considered for fixed $c$. For example choose a fixed $D\ge2$ with $c<c_D$ and apply [2, Theorem 1.1] to get $D$-independence with high probability. Apply Theorem B simultaneously for $2\le d<D$. If the generic completion rank is $d+2\ge4$, the graph is dependent in dimension $d$, hence has the required globally rigid redundant subgraph of linear order. The lower bound meets the upper bound. This proves Theorem A.

To answer [1, Question 2.6], take for instance $c=4$, strictly between the 2- and 3-orientability thresholds [2]. With high probability the graph is 2-dependent and 3-independent, so the two statistical parameters equal 4. Formula (15) for $d=2$ shows that the 2-redundant graph fails to equal the 3-core with probability bounded away from zero. More generally (15) quantifies this obstruction between successive orientability thresholds.

The same statements apply to the exact formulation using a.e. sample matrices, the trace minus log determinant objective on positive definite precision matrices supported by the graph, and the interior of the observed symmetric rank locus. A nonsingular Gaussian sample law has strictly positive Lebesgue density, so the almost-everywhere conditions coincide. The rank projection is semialgebraic and has full dimension exactly when it has nonempty interior. Replacing $c/n$ by $\min(1,c/n)$ changes only finitely many indices.

## References

1. D. I. Bernstein, S. Dewar, S. J. Gortler, A. Nixon, M. Sitharam and L. Theran, [Maximum likelihood thresholds via graph rigidity](https://arxiv.org/abs/2108.02185).
2. Y. Peled, [On the $d$-rigidity phase transition in random graphs][2].
3. S. Tanigawa, [Sufficient Conditions for the Global Rigidity of Graphs][3].
4. S. Janson and M. J. Luczak, [Asymptotic normality of the $k$-core in random graphs](https://arxiv.org/abs/math/0612827).
5. S. Janson, [The probability that a random multigraph is simple](https://arxiv.org/abs/math/0609802).

[2]: https://arxiv.org/abs/2605.25711
[3]: https://arxiv.org/abs/1403.3742
