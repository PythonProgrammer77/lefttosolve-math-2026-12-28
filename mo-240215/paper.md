# Where dimension loss forces failure of piecewise continuity

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Proposed partial answer to [Taras Banakh, MathOverflow 240215](https://mathoverflow.net/questions/240215), pending independent review.*

## 1. The result

All spaces below are separable metrizable. Let $f:X\to Y$ be a continuous bijection taking open sets to relative $G_\delta$ sets. Equivalently, it takes closed sets to relative $F_\sigma$ sets. Write $g=f^{-1}$. Call a map piecewise continuous if its domain is a union of countably many relatively closed sets on each of which the map is continuous.

Banakh asks whether $\dim X=\dim Y$, in particular whether $\dim Y=0$ implies $\dim X=0$. Here $\dim$ is covering dimension. Our result locates an obstruction on small subsets of the finer space.

**Theorem 1.** If $g|f(A)$ is piecewise continuous for every closed nowhere dense $A\subseteq X$, then
$$
 \dim X\le \dim Y \le \dim X+1
$$
for nonempty spaces, with the usual convention for infinity. In particular the zero-dimensional implication in the question holds under this local hypothesis.

In the first inequality, it even suffices that for each such $A$ the restriction of every continuous map $X\to [0,1]^{\dim Y+1}$, transported by $g$ to $f(A)$, is piecewise continuous, when $\dim Y$ is finite.

**Theorem 2.** Suppose $\dim Y=0<\dim X$. Then there is one continuous $h:X\to[0,1]$ and a family of continuum many pairwise disjoint closed nowhere dense sets $A$ in $X$ with the following property. Even the scalar function $h\circ g$ fails to be piecewise continuous on $f(A)$. More precisely one can use $A=h^{-1}(K)$ for Cantor sets $K$ in $(0,1)$. In **every** representation $f(A)=\bigcup_j F_j$ with $F_j$ closed in $Y$, for some $j$ the closure in $Y\times K$ of
$$
 \{(y,h(g(y))):y\in F_j\}
$$
has a vertical section containing a nonempty relatively open part of $K$.

The local hypothesis is strictly weaker than global piecewise continuity in models with the appropriate Luzin sets, as explained in Section 5. Neither theorem proves the unrestricted assertion in the question.

We use standard separable metric dimension theory, specifically the partition and sphere extension characterizations and the closed sum theorem in [R. Engelking, *Dimension Theory*, Chapter 1](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/engelking.pdf). We include the avoidance argument, as this is the step permitting a nowhere dense test in each finite dimension.

## 2. Essential families

Suppose $\dim Y\le n<\dim X$ and put $m=n+1$. There exist $m$ pairs $(A_i,B_i)$ of disjoint closed sets in $X$ such that any choice of closed partitions between the respective pairs has nonempty total intersection. Choose continuous $h_i:X\to[0,1]$ with the values zero and one on $A_i$ and $B_i$, respectively. Write $h=(h_i)$. For every continuous $s:Y\to(0,1)^m$ there is a coincidence
$$
 h(x)=s(f(x))\quad\text{for some }x\in X. \tag{1}
$$
Indeed, in each coordinate equality is a closed partition, using the two strict inequalities for the complementary sides.

We will restrict all choices of $s$ to a compact nowhere dense $K$ so that $A=h^{-1}(K)$ is also nowhere dense. We then only need information about $g$ on $f(A)$. For every such closed $A$, $f(A)$ is $F_\sigma$ in $Y$. If $h\circ g$ is piecewise continuous there, intersect its relatively closed pieces with a countable cover of $f(A)$ by sets closed in $Y$. This gives a cover by sets $F_j$ **closed in $Y$** with continuous $u_j=(h\circ g)|F_j$. It is enough to find $s:Y\to K$ avoiding all these $u_j$ at once.

## 3. A perforated compact set for the avoidance problem

Use the maximum norm in $\mathbb R^m$. The covering radius estimates below are in this norm.

**Lemma 3.** Given a countable set $D\subseteq[0,1]^m$, there is a nonempty compact $K\subset(0,1)^m$ disjoint from $D$, with empty interior, such that whenever $\dim Y\le m-1$, $F$ is closed in $Y$, and $u:F\to K$ is continuous, the set
$$
 \{s\in C(Y,K):\inf_{y\in F}\|s(y)-u(y)\|>0\}
$$
is open and dense in the uniform metric. Empty $F$ imposes no condition.

**Construction.** Enlarge $D$ to be dense. Take a closed cube $Q$ in the open unit cube with nonempty interior and boundary missing $D$, by countable avoidance of radii. Remove open cubes with pairwise disjoint closures inside its interior. At step $i$ take the first point of the enumeration of $D$ still in the remainder and center the next hole there. Choose its radius sufficiently small, also avoiding all of $D$ on the boundary. The following additional smallness rules specify the construction.

Write $M_i$ for the compact remainder after $i$ holes, with $M_0=Q$. For each $i$ choose a continuous map $p_i:M_i\to\operatorname{int}M_i$ moving points by less than $\eta_i=2^{-i-4}$. Such a map can be made on pairwise disjoint thin collars of the outer boundary and the finitely many hole boundaries. In the radial maximum-norm coordinate about each respective center, displace the boundary radius a small distance into $M_i$, tapering the displacement linearly to zero at the other end of the collar. Choose
$$
 0<b_i<\min\{\eta_i,\operatorname{dist}(p_i(M_i),\mathbb R^m\setminus\operatorname{int} M_i)\}.
$$
Require every future hole to have diameter less than $b_i/32$. At each step only finitely many bounds apply. The intersection $K$ of the $M_i$ contains the outer boundary, misses $D$ and has empty interior.

**Proof of the lemma.** Given $s_0:Y\to K$, choose $i$ large and write $b=b_i$, $p=p_i\circ s_0$. First perturb $p$ in the ambient Euclidean space to achieve uniform separation on $F$. On $F$ set $v=p-u$ and let $a=b/8$. On the closed set where $\|v\|\ge a$ the normalized map $v/\|v\|$ takes values on the unit sphere, homeomorphic to $S^{m-1}$. Extend this map over $F$ by the sphere extension theorem. Call the extension $e$. On $F$ replace $v$ by $e\max(\|v\|,a)$. The change is at most $2a$ and the new norm at least $a$. Extend the change coordinatewise over $Y$ by Tietze, retaining the bound $2a$.

Now perturb the resulting map by less than $a/4$ so that it misses the centers of all future holes. In the complete space of bounded continuous $\mathbb R^m$-valued maps, positive uniform distance from a fixed center is open dense by the same sphere argument with $F=Y$ and arbitrary small $a$. Apply Baire. The resulting map $s_1$ still takes values in $M_i$ since the total displacement from $p$ is less than $b$. On $F$ its distance from $u$ is at least $3a/4$.

Retract each later open hole minus its center radially to its boundary, leaving the rest of $M_i$ fixed. This map defined off the later centers is continuous. For example the finite modifications are continuous on that domain and converge uniformly since the hole diameters tend to zero. The total movement is at most $b/32=a/4$, because the holes are disjoint. Thus the resulting $K$-valued map has separation at least $a/2$ on $F$ and differs from $s_0$ by less than $2\eta_i$. This proves density. Openness follows from the triangle inequality. $\square$

Take $D$ to contain the image under $h$ of a countable dense subset of $X$. Then $h^{-1}(K)$ is closed and nowhere dense. Under the scalar or vector hypothesis of Theorem 1, Section 2 gives the countable family of closed-domain maps $u_j$. The space $C(Y,K)$ is nonempty and complete in the uniform metric. Lemma 3 and Baire give a map avoiding all $u_j$, contrary to (1). This proves the dimension loss bound.

## 4. Dimension increase and the scalar obstruction

For the second bound of Theorem 1 write $\dim X=n<\infty$. For any $y\in Y$ and neighborhood $U$ take a small metric ball centered at $y$ with closure inside $U$ and with sphere missing the image of a fixed countable dense subset of $X$. Its boundary has closed nowhere dense preimage $A$ in $X$. The inverse on $f(A)$ is piecewise continuous, so the closed sum theorem gives $\dim f(A)\le n$. Such a neighborhood base implies $\operatorname{ind}Y\le n+1$, as required by coincidence of dimensions. This bound uses the full local hypothesis.

For Theorem 2 use (1) with $m=1$. Take **any** Cantor set $K\subset(0,1)$ avoiding $h$ of a countable dense set. Such sets can be chosen pairwise disjoint in continuum many ways. Start with one Cantor set avoiding the countable set by nested intervals and decompose it using $2^\omega\cong 2^\omega\times2^\omega$. Then $A=h^{-1}(K)$ is closed nowhere dense.

Suppose, contrary to the claimed obstruction, that each closed graph hull $H_j$ displayed in Theorem 2 has only nowhere dense vertical sections. For any closed $H\subseteq Y\times K$ with this property, maps $s\in C(Y,K)$ with graph disjoint from $H$ can be found arbitrarily close to any prescribed map in a way that iterates. We give the details because $Y$ need not be compact and pointwise avoidance alone need not be open in the uniform metric.

Start with $Y$ paired with $K$. At stage $j$ we have a countable clopen partition of $Y$, each piece $P$ paired with a nonempty relatively clopen subset $L\subseteq K$. For each $y\in P$ choose a point of $L$ outside $H_j(y)$. Closedness gives an open neighborhood of $y$ and a nonempty clopen subset of $L$ of diameter less than $2^{-j}$ whose product misses $H_j$. Refine the neighborhoods into a countable disjoint clopen cover of $P$ by taking a countable cover of basic clopen sets and subtracting earlier ones. Pair each new piece with the corresponding smaller clopen set. The nested compact sets at every $y$ give a single value $s(y)$, continuous by the diameter bound. The graph misses every $H_j$, contradicting (1). A continuous scalar function on each $F_j$ would give singleton or empty sections. This proves Theorem 2.

## 5. The scope of the hypothesis

A related question about $\sigma$-continuity appears in [MO 275207](https://mathoverflow.net/questions/275207). Under CH, [Banakh and Bokalo, Example 9.3](https://arxiv.org/abs/0801.2131) provide the Pawlikowski map on the preimage of an uncountable Luzin subset $L$ of Baire space. In our direction take $X=L$ and $f$ the restriction of the inverse Pawlikowski map. The inverse $g$ is $G_\delta$-measurable but fails even to be continuous on a countable cover by arbitrary subspaces. Each closed nowhere dense subset of $L$ is countable, so our local hypothesis holds by using singletons. Both spaces in this illustration have dimension zero.

A product criterion goes in the other direction. If $g\times\operatorname{id}_{[0,1]}$ pulls back open sets to $G_\delta$ sets, then $g$ is globally piecewise continuous. Embed $X$ in the Hilbert cube by $e$ and take a continuous surjection $\pi$ onto the cube from the usual Cantor set $C\subset[0,1]$. The relation $e(x)=\pi(t)$ on $X\times C$ is closed in $X\times[0,1]$. Its preimage under the product map is $F_\sigma$. Project each closed piece to $Y$, a closed projection by compactness of $C$. On that projection $e\circ g$ is continuous, since the inverse image there of a closed set $D$ is obtained by restricting the piece to $t\in\pi^{-1}(D)$ and projecting again. These projections cover $Y$. Conversely a countable closed cover of continuity gives the product property immediately by testing closed preimages. This explains a difficulty in trying to construct a dimension change by taking products.

The obstruction in Theorem 2 is stronger than failure of piecewise continuity on the entire domain. To resolve the original question it would still be necessary to rule out such restrictions or construct an example, and to decide the possible increase in dimension.
