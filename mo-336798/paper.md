# Asymmetric graphs with one diagonal fibre in every fixed Weisfeiler-Leman dimension

**PythonProgrammer77 with OpenAI Codex, December 2026**

*An affirmative answer to the alternative question in [David Roberson's MathOverflow post 336798](https://mathoverflow.net/questions/336798). The stronger question of stability of the initial triple partition remains open here.*

## 1. Results and a concrete graph

**Theorem 1.** There is an asymmetric simple graph on 960 vertices in which all triples $(v,v,v)$ receive the same final 3-WL color.

**Theorem 2.** For every $k\ge2$ there is an asymmetric graph on $2^{O(k)}$ vertices with one diagonal fibre under $k$-WL. In fact there are exponentially many in $k^2$ pairwise nonisomorphic examples of the same order indistinguishable from each other by $k$-WL for large $k$.

We use the joint replacement version from the question. Initially an ordered $k$-tuple has its full equality and adjacency tables as color. At a refinement, retain that color and append the multiset over vertices $w$ of the **vectors** of $k$ colors obtained by replacing each coordinate in turn by the same $w$. A diagonal fibre is a color class containing a constant tuple. The local consistency of linear equations is a familiar source of difficulty for refinement, for example in [Dawar and Khan's construction of asymmetric graphs of large WL dimension](https://jgaa.info/index.php/jgaa/article/download/paper492/2466/2273). We arrange the tests cyclically so the equivalences can move every vertex to every other vertex.

For the explicit graph use vertices $(i,x)$ with $i\in\mathbb Z/15$ and $x\in\mathbb F_2^6$. Identify integers $0$ through $63$ with their bit vectors. In offset order $1,\ldots,14$ use
$$
 (L_1,\ldots,L_{14})=(24,2,12,7,1,10,61,16,41,27,52,59,48,34).
$$
There are no edges within a part of fixed $i$. For $i\ne j$ put an edge exactly when
$$
 L_{j-i}\cdot x+L_{i-j}\cdot y=\tau_{\{i,j\}},
 \qquad \tau_{\{i,j\}}={\bf1}_{\{\{i,j\}=\{0,1\}\}}, \tag{1}
$$
where the endpoints are $(i,x),(j,y)$ and the arithmetic is binary. The supplied graph6 file uses vertex numbers $64i+x$, starting at zero.

## 2. Local translations

In general let $m$ be odd and use the same construction on $\mathbb Z/m$ with $d$-bit labels and independent parts of size $2^d$. The twists $\tau$ may be any binary vector indexed by unordered pairs of distinct parts. Suppose every set of at most $k$ different label positions has independent vectors.

Compare graphs with the same labels and any twists $\tau,\tau'$, possibly equal. Relate two tuples if one is obtained by shifting every part by a common $h\in\mathbb Z/m$ and translating the vectors in each occupied part by some $b_i\in\mathbb F_2^d$, subject to
$$
 L_{j-i}\cdot b_i+L_{i-j}\cdot b_j
 =\tau_{\{i,j\}}+\tau'_{\{i+h,j+h\}} \tag{2}
$$
for all distinct occupied parts. This preserves equality and adjacency, so related tuples have the same initial color.

Given related tuples, retain the translations on occupied parts. For each fresh part $j$ solve (2) against the occupied $i$ for $b_j$. These equations have independent rows $L_{i-j}$, at most $k$ of them, so are always solvable. There is no need to impose equations between fresh parts. The resulting map on the entire vertex set is bijective. For every replacement vertex, this **one** bijection relates the resulting tuples in all $k$ positions, because each replacement uses at most one fresh part. Induction proves equality of colors at every round, with multiplicities.

Any two constant tuples are related by choosing the shift and one translation, with no equations. This proves the one-fibre assertion. Also the two graphs have the same counts of all tuple colors. Indeed start with empty lists, fix shift zero, and extend ordered prefixes of length less than $k$ using a bijection of the next vertices as just described. New lists satisfy (2) on their occupied parts. This constructs a bijection on the ordered $k$-tuples preserving all their colors.

## 3. Global rigidity

For two vertices in distinct parts the number of common neighbors is $(m-2)2^{d-2}$, by independence of two labels at each remaining part. For two distinct vertices in one part, each other part contributes zero or $2^{d-1}$ common neighbors. Since $m$ is odd, these two counts are distinguishable by divisibility. Thus every isomorphism induces a permutation of parts.

For a vertex $(i,x)$ its neighborhood in part $j$ specifies one of two distinct half-parts according to the bit $L_{j-i}\cdot x$. An isomorphism permutes these coordinate partitions, possibly interchanging the two sides separately for each coordinate. In particular the sets of offsets on which the bit sum is constant as $x$ varies must be preserved. These are precisely the zero-sum subsets of the list of vectors. This assertion needs no assumption that the isomorphism acts linearly.

Suppose offset 1 is identifiable from the family of zero-sum subsets, by a property unique to this position. It follows that the induced part permutation $\sigma$ satisfies $\sigma(i+1)=\sigma(i)+1$ at every part. Hence it is a cyclic shift. If the labels span $\mathbb F_2^d$, the map from part $i$ to part $i+h$ must then be a translation. In fact for its vector map $F_i$, every label takes a constant value on $F_i(x)+x$, so this vector is independent of $x$.

It remains to impose (2) simultaneously on all pairs. Denote its matrix by $A$, with $\binom m2$ rows and $md$ columns. Row $\{i,j\}$ has $L_{j-i}$ in block $i$, $L_{i-j}$ in block $j$ and zeros elsewhere. A graph is asymmetric if $A$ has full column rank and no nonzero shift $h$ has $\tau+\tau^{(h)}$ in the image of $A$, where $\tau^{(h)}_{\{i,j\}}=\tau_{\{i+h,j+h\}}$.

For (1) the labels span and all triples of labels are independent. The numbers of four-element zero-sum subsets through the respective label positions are
$$
 (8,6,7,7,9,9,6,7,9,7,0,10,10,9).
$$
The first entry is unique. The matrix $A$ has rank 90. Each of the 14 augmented matrices for the nonzero shifts has rank 91. This proves Theorem 1. The accompanying verifier computes all these integers by enumeration and binary elimination. No exploration of the triple refinement space is required.

For clarity, these examples fail stability of the initial triple partition. A nonadjacent pair in the same part and one in different parts have different common-neighbor counts. Tuples $(x,x,y)$ for such pairs have identical initial tables and different refinement multisets, which count common neighbors by testing adjacency to both retained vertices. This is why the result addresses precisely the alternative question.

## 4. Existence for all dimensions

Fix $k\ge2$, put $d=20(k+2)$, $m=20d+1$ and $r=(m-1)/2=10d$. Pick two sets $S,T$ of offsets in $1,\ldots,m-1$ of sizes $k+1,k+2$ respectively, meeting precisely at 1. Sample the labels uniformly subject to
$$
 \sum_{j\in S} L_j=\sum_{j\in T} L_j=0.
$$
This can be done by filling all but one private position of each set independently and uniformly, then solving for those two positions. The symmetric difference has size $2k+1>k+2$. Hence every nonempty set of size at most $k+2$ other than $S,T$ gives a constraint independent of the two planted ones, and has probability $2^{-d}$ of summing to zero. The probability of any such accident is at most
$$
 2^{-d}\sum_{i=0}^{k+2}\binom{m-1}{i}
 \le 2^{-d}\left(\frac{e(m-1)}{k+2}\right)^{k+2}
 = (400e/2^{20})^{k+2}.
$$
The inequality follows by bounding the sum with $x^{-(k+2)}(1+x)^{m-1}$ at $x=(k+2)/(m-1)$. In the absence of accidents we have both the required local independence and the intrinsic marker 1, the intersection of the two short dependencies.

We next bound the probability of rank deficiency of $A$. The homogeneous system consists of
$$
 L_j\cdot b_i+L_{m-j}\cdot b_{i+j}=0,\qquad
 i\in\mathbb Z/m,\quad 1\le j\le r.
$$
Extend scalars to the algebraic closure of the binary field. Since $m$ is odd, there are $m$ distinct roots $\zeta$ of $X^m-1$. The cyclic shifts on sequences of parts diagonalize in the basis $(\zeta^i)_i$ by the Vandermonde determinant. Substituting $b_i=\sum_\zeta\zeta^i v_\zeta$ shows that each $v_\zeta$ is annihilated by all rows
$$
 L_j+\zeta^j L_{m-j},\qquad 1\le j\le r.
$$
Discard each offset pair hitting $S\cup T$. At most $2k+2$ pairs are discarded. Keep any $9d$ remaining pairs. For fixed $\zeta$ the resulting rows are independent random draws. Conditionally on previous rows spanning a proper subspace, the next row is outside that subspace with probability at least $1/2$. Indeed, toggle a bit of $L_j$ in a standard basis direction outside it. At most one of the two resulting rows belongs to the subspace.

If these rows fail to span, there are at most $d-1$ rank increases. Enclose their positions in a set of $d-1$ positions. For any one such choice, requiring no increase elsewhere keeps the rank below $d$ and costs a factor at most $1/2$ at each of the other positions. A union bound over position sets and roots gives failure probability at most
$$
 m\binom{9d}{d-1}2^{-8d-1}\le m(9e/256)^d.
$$
The two failure estimates sum to less than one for $k\ge2$. Fix labels avoiding both failures. Full column rank implies that the labels span, since otherwise a nonzero vector orthogonal to them supported in a single part gives a kernel element.

Finally sample the $N=mr$ twist bits independently and uniformly. A nonidentity cyclic shift on unordered pairs has all orbit lengths odd and at least three. Indeed a nonzero shift fixes no vertex and cannot exchange two vertices when $m$ is odd. The kernel of $\tau\mapsto\tau+\tau^{(h)}$ consists of the vectors constant on each orbit, so its rank is at least $2N/3$. The probability that its value lies in the image of $A$ is therefore at most $2^{md-2N/3}$. The sum over nonzero shifts is smaller than $1/2$. Thus over half the twists give asymmetric graphs.

By Section 3 any one graph in this family can be isomorphic to at most $m2^{md}$ twists, since the shift and translations determine the new twist. We obtain at least $2^{N-1-md}/m$ isomorphism classes. Section 2 applies simultaneously to all of them. This proves Theorem 2 since $N-md=9md$ and the order is $m2^d$.
