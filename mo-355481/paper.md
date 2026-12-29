# Ordered cuts with a squared iterated logarithm, and feedback arcs at high directed girth

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed results, awaiting independent review. This is a partial solution of [MathOverflow 355481](https://mathoverflow.net/questions/355481).*

## 1. Results

In **Linear $s$-Cut** we have a directed graph with nonnegative arc costs and ordered distinct terminals $a_1,\ldots,a_s$. Delete arcs of minimum cost to destroy all paths $a_i\to a_j$ for $i<j$. The path LP assigns nonnegative lengths to the arcs, requiring every such path to have length at least one and minimizing the sum of length times cost.

Put
$$
 d(s)=\min\{d\ge0:s\le 2^{2^d}\},\qquad L(s)=(4d(s)+1)(2d(s)+1),
$$
where $d$ is integral.

**Theorem 1.** The integrality gap of this LP is at most $L(s)$. There is a polynomial-time approximation with the same guarantee for rational data. Thus the upper bound is $O((1+\log\log s)^2)$ for $s\ge2$.

Chekuri's [Oberwolfach question](https://ems.press/content/serial-article-files/46772#page=45), *Combinatorial Optimization*, Oberwolfach Reports 2018, p. 3013, records a logarithmic upper bound and asks if a constant suffices. Theorem 1 improves that upper bound. For a proposed unbounded lower bound see mariebks, note 2635047 on the [MO 355481 board](https://lefttosolve.com/p/mo-355481). We do not need a lower bound here. That note's formulation with simultaneous inequalities for all pairs of cumulative distribution functions motivated our approach.

The connection to feedback arcs uses a different result of mariebks, notes 2634307 and 2634360 on the same board. Let $G$ have $m$ arcs and directed girth $g$, and fix a minimum feedback arc set $B$ of size $b$. Write $D=G-B$ and write arc $i\in B$ as $v_i\to u_i$. For $r>0$ let $R_r$ be the digraph on $B$ in which $i\to j$ means
$$
                        d_D(u_i,v_j)<r
$$
using unit arc lengths, distance zero to oneself and infinite distance for missing paths. Allow loops. For $S\subseteq B$ suppose there is a map $\ell:S\to\{1,\ldots,h\}$ strictly increasing along every arc of $R_r[S]$.

**Theorem 2.** Under this ordered return-path condition,
$$
                        |S|\le \frac{m-b}{r} L(h+1).              \tag{1}
$$
This replaces the logarithmic dependence on height in note 2634307. In particular, suppose $1\le k$, $m\le kg$, and a fraction at least $\beta>0$ of $B$ induces an acyclic subgraph of $R_{g/t}$ for $t\ge1$. With $A=kt/\beta$,
$$
                  b=O\big(A(1+\log\log(3+A))^2\big).            \tag{2}
$$
Thus even $t/\beta$ of order $\log(2+k)/(1+\log\log(3+k))^2$ suffices for the requested $O(k\log(2+k))$ estimate. When $t$ and $1/\beta$ are bounded, the estimate improves to $O(k(1+\log\log(3+k))^2)$.

In general we have no such control on the shortcut digraphs. The question asks whether the extra $\log\log k$ in [Seymour's upper bound](https://doi.org/10.1007/BF01200760) can be removed for **every** digraph. Theorems 1 and 2 do not settle that question.

## 2. The rounding lemma

An input is a nondecreasing array $p=(p_1,\ldots,p_{s-1})$ in $[0,1]$. Set $p_0=0$ and $p_s=1$. Think of it as a cumulative distribution. The output is a label in $\{1,\ldots,s\}$. We need a common random function for all inputs.

**Lemma.** There is a random function $F$ such that
$$
 \begin{split}
 p_{F(p)-1}&<1,\qquad p_{F(p)}>0,\\
 \Pr[F(p)<F(q)]&\le L(s)\,\max_{0\le i\le s}(p_i-q_i).
 \end{split}                                                        \tag{3}
$$
The first condition requires only that the label lie between the first and last possible outcomes of the distribution. It need not itself carry positive mass. The one-sided difference in the second condition is essential.

**Construction.** Set $d=d(s)$ and $M=2d+1$. Pad the arrays by terminal ones to $N_0=2^{2^d}$ labels. A routine at depth $a$ handles $N_a=2^{2^{d-a}}$ labels using the $N_a-1$ internal entries of its array. Its thresholds are strictly inside
$$
                    I_a=(a/M,1-a/M).
$$
All threshold draws at distinct places in the procedure are independent. The same draw at a given place applies to both inputs being compared. At $a=d$, there are two labels. Draw uniformly in $I_d$ and return the first label if the single entry reaches the threshold, the second otherwise.

For $a<d$ put $B_0=N_{a+1}$, so $N_a=B_0^2$. First choose among $B_0$ consecutive blocks of $B_0$ labels each, using the entries at their internal boundaries
$$
                    p_{B_0},p_{2B_0},\ldots,p_{(B_0-1)B_0}.
$$
Then choose a label within the selected block using the internal entries of that block. Both selections use the following rule on their respective $B_0-1$ entries $z$. Keep these entries on their original scale.

1. Draw uniformly in $(a/M,(a+1)/M)$. If $z_1$ reaches the threshold, take the first option.
2. Otherwise draw uniformly in $(1-(a+1)/M,1-a/M)$. If $z_{B_0-1}$ is below the threshold, take the last option.
3. Otherwise call the depth $a+1$ routine on $z$.

The second selection uses independent randomness for each block, also independent of the first selection. All choices can be sampled before evaluating any input.

**Threshold invariant.** For any boundary $j$ in a depth $a$ routine, an output at most $j$ requires $p_j>a/M$, and an output greater than $j$ requires $p_j<1-a/M$. For the binary routine this is immediate. For the selection rule, a first or last option obtained directly has the property by the test and monotonicity of the entries. On a recursive call the invariant is stronger. Combining the two selections gives the invariant for any boundary, since one can compare at a block boundary when the output and the queried boundary are in different blocks, and otherwise use the within-block comparison. This proves the first part of (3) and justifies padding. It also shows that a recursive call in step 3 can give neither the first nor the last option. In particular the recursive call is unreachable when $B_0=2$.

**The charge for recursive calls.** Fix two arrays $p,q$ and write $\epsilon=\max_i(p_i-q_i)$, including endpoints. A bad comparison means the output for $p$ is **smaller**. At one selection a bad comparison due to differing direct tests has probability at most $2M\epsilon$, by the union bound on the two intervals of width $1/M$. Indeed the lower test can cause this only if the first entry for $p$ reaches the threshold and that for $q$ does not. The upper test, reached by both, can cause it only if the last entry for $q$ falls below the threshold and that for $p$ does not. Whenever a subarray is used, its one-sided difference is at most $\epsilon$.

The key is that we need pay for at most **one** recursive comparison, even though a routine makes two selections. For the block selection, a bad comparison arising from two calls in step 3 is possible only if some block boundary $j$ satisfies
$$
                    p_j>(a+1)/M,\qquad q_j<1-(a+1)/M .          \tag{4}
$$
Indeed a boundary between the returned options satisfies this by the deeper invariant. If no such boundary exists, only the within-block selection can incur a bad recursive comparison. If such a boundary exists, consider any block to which the two inputs might both proceed. For a block to its left the last internal entry of $q$ is at most $q_j$, so $q$ must take a direct option. For a block to its right the first internal entry of $p$ is at least $p_j$, so $p$ must take the first option. Thus in this case the two inputs can never both need the recursive call in the within-block selection.

Whether (4) holds depends only on the input arrays. In bounding the second selection we can condition on the common block, since the fresh thresholds in it remain independent. If different blocks were chosen there is no further comparison to pay for. Consequently valid bad-comparison probability coefficients $C_a$ satisfy
$$
                 C_d=M,\qquad C_a=4M+C_{a+1}.
$$
Here the two direct-test charges are paid in full. This gives $C_0=(4d+1)M$ and proves (3).

## 3. Applications

**Linear Cut.** Fix feasible path lengths $x_e$ in the LP. For a vertex $w$ let
$$
 p_j(w)=\max(0,1-d_x(\{a_1,\ldots,a_j\},w)),\quad 1\le j<s,
$$
where $d_x$ is shortest path length. These entries are nondecreasing. Terminal $a_i$ has a step from zero to one at $i$ and is forced to have label $i$. For any arc $e=wy$ we have $p_j(w)-p_j(y)\le x_e$ by concatenating paths. Delete arcs on which $F$ increases strictly. The surviving labels are nonincreasing along every path, so the deletion is feasible. Its expected cost is at most $L(s)\sum c_e x_e$ by (3), proving the gap estimate.

The LP is polynomially solvable, for example by keeping a potential between zero and one for each source terminal, equal to zero there and one on later terminals, whose increase along an arc is at most the arc length. The truncated distances give the converse to summation along paths. The padded size is at most $s^2$ for $s\ge2$. The entire random decision procedure has polynomial size. For $N=B_0^2$ it uses one selection on $B_0$ options and $B_0$ further selections of that size, each using two direct comparisons and a smaller routine. Thus the number of random variables is bounded by a polynomial, for instance by induction with a constant times $N^2$.

For clarity, the approximation can also be deterministic. For each threshold, partition its interval at all input entries tested there and represent each nonempty piece by an interior point with probability proportional to its length. Endpoints have probability zero. Conditional on any fixed subset of threshold choices, compute the pair distribution of outputs for an arc recursively. For a single selection, condition on the two direct tests and use the deeper pair law if both enter, or its relevant marginal if just one enters. For the full routine first compute the pair of block indices. Different blocks already decide the comparison. For a full pair distribution use independent within-block marginal laws in that case, and the within-block joint law in a shared block. These finite tables have polynomial size and each subroutine location can be evaluated once for a given arc. The denominators of probabilities divide products of common denominators for the threshold choices, of polynomial bit length on rational inputs. This computes the conditional expected deletion cost. Fix thresholds successively without increasing it.

**Feedback arcs.** Use the notation in Theorem 2. Assume $S$ is nonempty and put $c_i=h+1-\ell(i)$ for $i\in S$. Define arrays with $h+1$ labels by
$$
 p_j(w)=\max\left(\{0\}\cup
        \left\{1-\frac{d_D(u_i,w)}{r}:i\in S,\ c_i\le j\right\}\right)
        \quad (1\le j\le h).
$$
Ignore terms of infinite distance. Then $p_{c_i}(u_i)=1$ and $p_{c_i}(v_i)=0$. For the latter, any source $u_l$ in the maximum has $\ell(l)\ge\ell(i)$, so a path of length less than $r$ would violate the strict increase condition. This also handles equal levels and the case $l=i$.

Every restored arc $v_i\to u_i$ of $S$ strictly decreases the label. Delete from $D$ just the strictly increasing arcs. Each has deletion probability at most $L(h+1)/r$. Restoring $S$ now creates no cycle, as such a cycle would contain a strict decrease and no increase. The rest of $D$ was acyclic already. Minimality of $B$ forces deletion of at least $|S|$ arcs in $D$ in every outcome. Taking expectations proves (1).

For (2), topologically order the acyclic subset, so $h\le b$. Substitution yields $b\le A L(b+1)$. The ratio $L(b+1)/\sqrt b$ is bounded for $b\ge1$, giving $b=O(A^2)$ first. Substitute this into $L(b+1)$ to obtain (2). The claimed range of $t/\beta$ follows since $A$ is then at most polynomial in $2+k$.

## 4. Several distance scales

One can charge for arbitrarily many **ordered blocks** at a given distance scale in a single use of the lemma. This is useful when the shortcut graph has cycles. The following rule also covers simultaneous restoration of a group of labels.

Work with a nonempty $S\subseteq B$. Construct a finite rooted tree beginning with $S$. At any node containing $U$ take a partition into nonempty ordered blocks $U_1,\ldots,U_j$ and choose $r>0$. Require
$$
        d_D(u_i,v_l)\ge r\quad(i\in U_a,\ l\in U_c,\ a>c).
                                                               \tag{4a}
$$
One may declare a block finished if the same inequality holds within the block, including self pairs. Recurse separately on all unfinished blocks. Require termination with all labels finished. At this node charge $L(2j+1)/r$. The cost of the tree is the largest sum of charges along a root-to-finish path.

**Theorem 3.** For such a tree of cost $W$, one has $|S|\le (m-b)W$. Consequently a fractional cover by trees also suffices. If $S_t$ have trees of costs $W_t$ and $\lambda_t\ge0$ satisfy $\sum_{t:i\in S_t}\lambda_t\ge1$ for each $i\in B$, then
$$
                         b\le(m-b)\sum_t\lambda_t W_t .         \tag{5}
$$

**Proof.** In a subproblem use the current acyclic supply graph, initially $D$. Give block $a$ the integer $c_a=2(j+1-a)$. We seek labels in $\{1,\ldots,2j+1\}$ with
$$
       F(u_i)\le c_a,\qquad F(v_i)\ge c_a+\delta_a
       \qquad(i\in U_a),
$$
where $\delta_a=1$ for a finished block and zero otherwise. Define the input entry at position $l$ by the maximum of zero and $1-d(u_i,w)/r$ over the sources with $c_a\le l$, using current distances. The entry at $c_a$ is one at $u_i$. At $v_i$ the entry at $c_a+\delta_a-1$ vanishes by (4a) and, for a finished block, the internal condition. Distances cannot have decreased. Thus the inequalities hold. Remove increasing supply arcs with total cost in arc count at most the charge times the current supply arc count.

Every restored arc weakly decreases the label, strictly in a finished block. Any surviving cycle must be monochromatic. It must contain a restored arc, and every such arc on it must come from the same unfinished block $a$ and have both endpoints labeled $c_a$. Pass to that child just the induced remaining supply graph on vertices labeled $c_a$ and the corresponding restored arcs with both ends there. Missing labels can be ignored in the child's partition. If necessary, keep empty blocks at their old places in the formulas. Different children receive disjoint vertex sets, so the total number of passed supply arcs is at most the parent supply size. Induction gives total deletions at most $(m-b)W$. Restore the full set $S$ and keep $B\setminus S$ deleted. Minimality gives the result. Summing gives (5).

For a concrete consequence put
$$
     J(b)=1+\log\log(3+b).
$$
Suppose a fixed positive fraction of $B$ has such a tree with radii satisfying $\sum_{\text{path}}g/r=O(\log(2+b)/J(b)^2)$ on every path. Then $b=O(k\log(2+k))$. Indeed $j\le b$ bounds every $L(2j+1)$ by $O(J(b)^2)$. Hence $b=O(k\log(2+b))$, and taking first the rough bound $b=O(k^2)$ proves the claim. There is no bound on the number of blocks per split apart from the number of labels themselves.

**A limit of the criterion.** Girth by itself only implies that a cycle of $l$ labels in $R_r$ has $l(r+1)>g$, by lifting to a closed walk. Even when $B$ is minimum, short transitions can go around a cycle of labels. For example take $t\ge3$ pairs $u_i,v_i$ and arcs $v_i\to u_i$, with $i$ cyclic modulo $t$. Add one private directed path of length $g-1$ from $u_i$ to $v_i$ for each $i$, and an arc $u_i\to v_{i+1}$. Take $3\le g\le2t$. The $t$ edge-disjoint private cycles force the displayed feedback set to be minimum. The only simple cycles have lengths $g$ and $2t$, and all cross transitions occur already for $r>1$. This example rules out assuming that the whole shortcut graph is acyclic. It does not rule out large acyclic portions.

## Verification and remaining question

The file `verify.py` computes exact joint probabilities on finite grids and checks the ordered return construction on all loopless labeled digraphs of order four. The general proofs are above. The missing step for the unrestricted question is a suitable cover or an argument handling the portions where the short returns resist ordering. No general bound on the cost in (5) of the required order has been established here.
