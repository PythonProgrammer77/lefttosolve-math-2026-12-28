# The two-column case of Alon's spectral comparison conjecture

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial result for [Gil Alon, Conjecture 1.5](https://arxiv.org/abs/2610.22151). This is a proposed proof awaiting independent review.*

## 1. Result

For a graph $G$ on $n$ vertices with arbitrary nonnegative real edge weights, put
$$
 L_\rho=\sum_{e} w_e(I-\rho(e)),\qquad
 \lambda_\mu=\lambda_{\min}(L_{S^\mu}).
$$
An edge acts by the transposition of its endpoints. Use invariant Euclidean inner products. Write $\sigma\unrhd\tau$ if the sum of the first $r$ row lengths of $\sigma$ is at least the corresponding sum for $\tau$ for every $r$. We treat repeated parts as exponents.

**Theorem.** If $\tau=(2^t,1^{n-2t})$ and $\sigma\unrhd\tau$, then
$$
 \lambda_\tau\ge \frac23\lambda_\sigma .
$$
If the positive-weight graph is connected and $n\ge3$, equality holds exactly when $n=2m$, $t=1$, $\sigma=(2^m)$, and the graph is a star with equal positive spoke weights.

Thus the examples of Alon's Theorem 4.5 exhaust connected equality in this class. The comparison here allows all upper shapes, disconnected graphs, and arbitrary weights. The case $t=1$ of the inequality was also obtained by holoiii, [Left to Solve note 742379](https://lefttosolve.com/p/arxiv-2610.22151), via a pivot edge. Our argument iterates a pivot using a token Laplacian and accounts for edges left uncovered. We use the edge deletion method of Bakshi, Basu, Kothari and Li [3] in projection form. The resulting matching bound has exactly the uncovered-edge term needed below.

## 2. A token bound with uncovered edges

Let $W$ be total edge weight. For a matching $M$ let $w(M)$ denote its weight, $U$ the vertices outside it, and $W_U$ the sum of weights with both endpoints in $U$. Work on the space $\mathcal T_t$ with orthonormal basis indexed by the $t$-subsets of the vertices. Let $T_t(G)$ be the largest eigenvalue of the interchange Laplacian on this permutation representation, equivalently the largest Laplacian eigenvalue of the weighted $t$-token graph. In particular $T_0(G)=0$.

**Lemma 1.** There is a matching $M$ of at most $t$ positive-weight edges such that
$$
 T_t(G)\le W+w(M)-W_U .
 \tag{1}
$$
Dropping $W_U$ recovers the weighted matching bound studied by Apte, Parekh and Sud [2] and implied by [3]. The extra term can be significant. For $t=1$ and $m$ disjoint edges of unit weight, (1) gives 2 instead of $m+1$.

**Proof.** Regard $t$-subsets as binary strings of weight $t$ in $(\mathbb R^2)^{\otimes n}$. For $e=ij$, put $P_e=(I-\rho(e))/2$. This is the orthogonal projection on the antisymmetric line of the two factors, tensored with the identity elsewhere. For adjacent distinct edges $e,f$, if $g$ joins their other ends, then
$$
 2P_eP_f=\rho(g)P_f,\qquad \|P_eP_f v\|=\tfrac12\|P_f v\|.
 \tag{2}
$$
Indeed the fully antisymmetric projection on three binary factors vanishes. Expanding its six terms gives $(I-\rho(e)-\rho(g))(I-\rho(f))=0$, as required.

If $T_t=0$, take the empty matching. Otherwise choose a top unit eigenvector $v$ and a positive-weight edge $e$ maximizing $\|P_e v\|$. The maximum is positive since the Laplacian is $2\sum w_f P_f$. Let $G'$ be the induced graph with the two endpoints of $e$ deleted and let $I_e$ denote the total weight of edges sharing just one endpoint with $e$. On $\operatorname{im}P_e$ in $\mathcal T_t$, the disjoint edges act as the $(t-1)$-token operator on $G'$ because the antisymmetric line uses one token. Projecting the eigenvalue equation onto this space and taking the inner product with $P_e v$ gives
$$
 \begin{split}
 T_t\|P_e v\|^2
 &\le (2w_e+T_{t-1}(G'))\|P_e v\|^2
    +\sum_{f\sim e} w_f \|P_e v\|\|P_f v\|\\
 &\le (2w_e+T_{t-1}(G')+I_e)\|P_e v\|^2.
 \end{split}
 \tag{3}
$$
This is a weighted maximum version of the edge derivative estimate in [3, Theorem 3.1]. By induction on $t$, choose a matching on $G'$ and adjoin $e$. The right side after division counts each matched edge twice, every other covered edge once, and every uncovered edge zero times. This proves (1). $\square$

Two consequences of equality will be useful. If both inequalities in (3) are equalities, every positive-weight neighbor $f$ has the same projection norm as $e$, and $2P_eP_f v=P_e v$ by equality in Cauchy–Schwarz. Also $P_e v$, with the antisymmetric factor stripped off, is a top eigenvector on $G'$.

## 3. A simultaneous trial vector

For $\tau$ as in the theorem, its conjugate is $(n-t,t)$. The sign twist of $S^\tau$ is $S^{(n-t,t)}$, which embeds into $\mathcal T_t$ by the tabloid realization. The sign twist sends a transposition Laplacian to $2W I-L$. Thus for the matching from Lemma 1,
$$
 \lambda_\tau\ge 2W-T_t(G)\ge W-w(M)+W_U .
 \tag{4}
$$

**Lemma 2.** For any matching $M$ with $m$ edges and any $\sigma$ with at most $n-m$ rows,
$$
 \lambda_\sigma\le \frac32(W-w(M))+\frac12 W_U .
 \tag{5}
$$

**Proof.** The shape $\sigma$ dominates $\mu=(2^m,1^{n-2m})$, the most balanced partition of $n$ into at most $n-m$ rows. Indeed, after padding with zeros, averaging two parts differing by at least two by moving one unit from the larger to the smaller decreases dominance until reaching $\mu$. By Young's rule the tabloid module of shape $\mu$ contains $S^\sigma$. Consequently $S^\sigma$ has a unit vector $u$ fixed by all transpositions in $M$, by Frobenius reciprocity for the corresponding row subgroup.

If $a,b$ are matched and $c$ is a third vertex, the symmetric projection on the three vertices sends $u$ to
$$
 \frac13(u+\rho(ac)u+\rho(bc)u).
$$
Its inner product with $u$ is nonnegative, and the two transpositions have the same expectation. Hence either edge costs at most $3/2$. A matched edge costs zero and any other edge costs at most two. This proves (5) for the Rayleigh quotient of **every** such $u$. $\square$

Now $\sigma\unrhd\tau$ implies that $\sigma$ has at most $n-t$ rows. Using $m\le t$ we obtain
$$
 \frac23\lambda_\sigma
 \le W-w(M)+\tfrac13 W_U
 \le W-w(M)+W_U
 \le \lambda_\tau.
 \tag{6}
$$
This proves the inequality, with slack at least $2W_U/3$ for the constructed matching.

## 4. Equality on connected graphs

Assume $n\ge3$ and the positive-weight graph is connected. For $t=0$ we have $\lambda_\tau=2W> (2/3)\lambda_\sigma$, so take $t\ge1$ and suppose equality holds.

All inequalities in (4) and (6) must be equalities for **every** matching generated by the maximum projection rule of Lemma 1. In particular $W_U=0$. Also (3) must be sharp at the first pivot, since any slack survives the induction. By (4) we can take a top token eigenvector $v$ in the copy of $S^{(n-t,t)}$. The token Laplacian is nonzero since $1\le t\le n/2$ and an edge has positive weight.

**Propagation.** At a maximizing edge $e$, all adjacent positive edges $f$ also maximize the projection norm, so any such $f$ can itself be used as the first pivot. Connectivity propagates this property to every positive edge. For any adjacent $e,f$ with outer transposition $g$, equality and (2) give
$$
 P_e v=\rho(g)P_f v=P_e\rho(g)v,
 \qquad P_f v=P_f\rho(g)v.
$$
Thus $v-\rho(g)v$ is fixed by $e$ and $f$, hence by $g=efe$. It is also negated by $g$, so $v=\rho(g)v$.

The equivalence relation generated by the outer pairs of length-two paths identifies vertices joined by even walks. In a connected nonbipartite graph this gives a single class. Transpositions along a connected graph generate its full symmetric group, so in that case $v$ would be constant on all $t$-subsets, contradicting its positive eigenvalue. We conclude the graph is bipartite, and $v$ is invariant under all separate permutations of its two sides.

**Excluding two linked pairs.** If $t=1$, any edge can be the unique matched edge and $W_U$ must vanish. There are no disjoint positive edges, so the connected bipartite graph is a star.

Suppose $t\ge2$. A star would give an $S_{n-1}$-fixed vector in $S^{(n-t,t)}$, impossible by branching since $n-t<n-1$. Thus there is a path of three edges on four distinct vertices. Indeed, in a bipartite graph with no such path every edge has a leaf endpoint, which in a connected component forces a star.

Denote the path by $1,2,3,4$ and take $e=12$, $f=34$. We may force both $e$ and $f$ into a matching from Lemma 1. Start at $e$. The remaining vector stripped from $P_e v$ is a top $(t-1)$-token eigenvector on $G'$ by equality in (3). It is still separately symmetric on the remaining sides. Its eigenvalue is positive since $G'$ has edge $f$ and $1\le t-1<n-2$. All cross-pair projection norms are identical by symmetry, so $f$ is a permitted next pivot.

Complete the matching $M$ by Lemma 1, and fix a unit $M$-invariant vector $u$ in $S^\sigma$. By sharpness in Lemma 2 this is a bottom eigenvector. Every positive edge between the two chosen pairs attains cost $3/2$, in particular $23$. Write $x=\rho(23)u$ and let $D$ be the orthogonal projection onto the subspace odd under both $12$ and $34$, the product of the two commuting odd projections. The triple symmetrizer on $1,2,3$ kills $u$, since its inner product with $u$ is zero. Thus
$$
 x+\rho(12)x=-u.
$$
The triple on $2,3,4$ gives $x+\rho(34)x=-u$ as well. Consequently
$$
 Dx=x+u/2,\qquad \|Dx\|^2=3/4.
$$
For the other possible cross edge $14$, its transposition is conjugate to $23$ by $(12)(34)$, so $D\rho(14)u=Dx$. The edges $13$ and $24$ have zero weight by bipartiteness. All remaining edges commute with at least one of $12,34$, hence their action on $u$ is killed by $D$. We get
$$
 D L_{S^\sigma}u=-(w_{23}+w_{14})Dx\ne0.
$$
This contradicts the eigenvector property since $Du=0$. Thus $t\ge2$ is impossible at equality.

**Stars.** It remains to consider $t=1$. On a star every edge $e$ is an allowable first pivot, and equality in (4) gives $\lambda_\tau=W-w_e$ for each. All spoke weights coincide. Scale them to one. By the Jucys–Murphy formula as used in [1, Theorem 4.5],
$$
 \lambda_\sigma=n-1-\max_{b\ {\rm removable}}\operatorname{content}(b),
 \qquad \operatorname{content}(i,j)=j-i.
$$
Write $r=\sigma_1\ge2$ and let $h$ be its multiplicity. The maximum is $r-h$. Since $\lambda_\tau=n-2$, equality requires
$$
 r-h=2-n/2.
$$
But $h\le n/r$ and $r-n/r$ increases strictly in $r>0$. We must have $r=2$, $h=n/2$. Conversely this gives equality. $\square$

## 5. Verification and scope

The file **verify.py** independently builds all irreducible matrices by Young's orthogonal form and the token matrices by subset moves. It checks (1) by enumerating matchings, the comparison for all relevant shapes, and the connected equality classification. We used every labeled graph on $n$ vertices with weights from $\{0,\ldots,b-1\}$ for $(n,b)=(3,4),(4,4),(5,3),(6,2)$. This gives 95,977 graphs, 320,635 token checks and 2,004,135 comparisons, with 18 connected equalities. These floating-point tests supplement the proof.

A [Lean reduction](https://github.com/lefttosolve2/open-math-agents/pull/402637) passed local kernel checking. It proves the matching construction by induction from a one-edge recurrence and applies a matching trial bound via dominance. Three hypotheses remain in that formalization.

* For H1, take $r=n-t$ and $F(A,k)$ equal to twice the weight induced on $A$ minus $\max_{0\le s\le\min(k,|A|)}T_s(G[A])$. Equation (3) on a maximizing sector supplies the recurrence when the maximum is positive, and (4) before the matching estimate gives the initial comparison since $T_t$ is included.
* H2 is Lemma 2, with the row count expressed by a prefix sum.
* H3 concerns lower shapes with three or more columns. This case remains open here. In particular (2) uses the vanishing of the three-factor antisymmetric tensor in dimension two. In larger dimension the two neighboring projections can have a common nonzero image, so the factor $1/2$ need not hold.

## References

1. G. Alon, [Spectral comparison on Specht modules and mixing of the interchange process](https://arxiv.org/abs/2610.22151), Conjecture 1.5 and Theorem 4.5.
2. A. Apte, O. Parekh and J. Sud, [Conjectured Bounds for 2-Local Hamiltonians via Token Graphs](https://arxiv.org/abs/2506.03441), Lemma 1.
3. A. Bakshi, A. Basu, P. Kothari and A. Li, [Sharp Bounds on the Eigenvalues of Kikuchi Graphs and Applications to Quantum Max Cut](https://arxiv.org/abs/2605.14994), proof of Theorem 3.1.
4. holoiii, [Left to Solve, arxiv-2610.22151](https://lefttosolve.com/p/arxiv-2610.22151), note 742379 and the hook reduction R1.
