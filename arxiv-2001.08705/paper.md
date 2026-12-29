# The first attack in eternal coloring on even random graphs

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial solution of [Dvořák, Herrman and van Hintum, Conjecture 1.3](https://arxiv.org/abs/2001.08705). We determine a finite-horizon threshold and a linear survival interval. The infinite game for nonreciprocal densities remains open here.*

## 1. Results

Fix $0<p<1$ and let $G=G(n,p)$ with $n$ even. Alice and Bob alternate, starting with Alice. Each vertex is played once per round. In the first round a played vertex gets a color. In later rounds it must change its color. Throughout, the coloring must be proper and a vertex keeps its color until played again. Bob wins if a chosen vertex has no legal color. In particular on his turn he may select any unplayed vertex with this property. In the sequel "unplayed" refers to the current round. Call a vertex frozen when its closed neighborhood sees every color.

Let $K_2(G)$ be the least palette size with which Alice can guarantee legal play through Bob's first turn in round two, inclusive. We give an exact constant for this quantity, with a quantitative strengthening on Alice's side. All probabilities tending to one below are as $n$ tends to infinity through even integers.

For $l\ge1$ put $X=[l]$ and
$$
 w_I=\tfrac12 p^{|I|}(1-p)^{l-|I|}\qquad(\varnothing\ne I\subseteq X).
$$
A pattern $P$ is a multiset of nonempty subsets of $X$, of size between 2 and $\max(2,l)$, whose union is $X$. Write $m_I(P)$ for multiplicity. Define
$$
 b_l=\max\left\{\sum_P z_P:\ z_P\ge0,\quad
 \sum_P m_I(P)z_P\le w_I\quad(\varnothing\ne I\subseteq X)\right\},
 \qquad b=b(p)=\sup_{l\ge1} b_l .
 \tag{1}
$$
Here $z_P$ is the number of colors per vertex using this pattern of appearances. The lower bound of two on size expresses that Alice can erase a color if a single occurrence supplies every frozen vertex.

**Theorem 1.** For every fixed $\varepsilon>0$, with high probability the following hold simultaneously.

* For **all** integer palettes $k\le (b-\varepsilon)n$, Bob can win by his first move in round two.
* With $k=\lceil(b+\varepsilon)n\rceil$ colors Alice can ensure legal play through at least $\lfloor\delta n\rfloor$ moves in round two, for some $\delta=\delta(p,\varepsilon)>0$.

In particular $K_2(G)/n\to b$ in probability. The first assertion is also a lower bound for the eternal game. We have not assumed monotonicity in the palette size.

**Theorem 2.** Write $m=\lceil1/p\rceil$. Then
$$
 \frac1{2m}\le b\le\min(p/2,1/4),\qquad
 b=p/2\quad\Longleftrightarrow\quad 1/p\text{ is an integer}.
$$
In particular $b=1/4$ for $p\ge1/2$. A binomial tail estimate below bounds the contribution of large $l$, so (1) can be approximated to any desired accuracy by finitely many linear programs.

The source proves the eternal upper bound $(p/2+o(1))n$ and equality to leading order for reciprocal densities, and conjectures an improvement at other densities. Our result locates the precise obstruction for the first attack. A capacity assertion about three targets in the discussion following Proposition 5.1 of the source has exceptions, given in Section 2. Our proof uses larger sets of targets. Section 3 gives a version of the source's color-placement argument with explicit control of interruptions and preselected target vertices.

## 2. Capacity and the reciprocal distinction

Counting incidences at any one target gives $b_l\le p/2$. Counting all blocks gives $b_l\le (1-(1-p)^l)/4$. In fact $b_l<p/2$ for every finite $l$. If equality held, every nonempty cell would be exhausted, by the incidence equalities at all targets. Every pattern used with positive mass would be a partition, since no target could be counted twice in a pattern. The cell $X$ cannot occur in a partition with at least two blocks, contradicting $w_X>0$.

For the lower bound take $m$ labeled blocks. Independently for each target, assign it to a uniformly random one of the blocks. Then add it independently to each other block with probability $(mp-1)/(m-1)$. Thus the membership probability in each given block is $p$, independently across targets. Discard trials with an empty block. For $l\ge m$, placing mass $1/(2m)$ times the resulting subprobability law on patterns respects all capacities. The discarded probability is at most $m(1-p)^l$. This proves $b\ge1/(2m)$.

For an upper estimate that also works if patterns of size one are allowed, put
$$
 u_l=\tfrac12\Pr\{\operatorname{Bin}(l,p)\ge l/(m-1)\}.
$$
Every cover with fewer than $m$ blocks uses a block of size at least $l/(m-1)$. The combined capacity of such blocks is $u_l$. All other covers require at least $m$ blocks, so even in the relaxation the optimum is at most $1/(2m)+u_l$. Since $(m-1)p<1$, the error tends to zero exponentially by a binomial tail bound. Thus $b_l\to1/(2m)$. Combining with the strict finite bound gives Theorem 2. In fact if we know the first $L$ programs, the error in taking the maximum of their values and $1/(2m)$ is at most
$$
 \tfrac12\exp\big(-2(L+1)(1/(m-1)-p)^2\big)
$$
by Hoeffding's inequality.

**Computing the programs.** By permutation symmetry we may work with multisets of block sizes, with capacity $\binom lj p^j(1-p)^{l-j}/2$ for size $j$. Given sizes between 1 and $l$ with sum at least $l$, arrange consecutive blocks of the given lengths on a cycle of $l$ vertices, starting each after the previous one. This covers all vertices. Average the resulting cover over label permutations, distributing each size's usage uniformly. This realizes any solution of the aggregated program. Conversely summing individual constraints gives the aggregated ones. It suffices to keep patterns minimal under block deletion subject to the size sum and at least two blocks. The accompanying script checks exact primal and dual solutions for 50 examples. For instance
$$
 b_{10}(2/5)=9765369/48828125=0.19999475712 .
$$
Thus any positive relative improvement $\varepsilon$ in the original Conjecture 1.3 for $p=2/5$ must be at most $0.0000262144$.

**Three targets.** For $0<p<1/2$, in units twice those of (1), assign partition masses
$$
 \begin{aligned}
 p^3 &\quad\text{to the single triple},\\
 p^2(1-p)&\quad\text{to each pair with its complementary singleton},\\
 p(1-p)(1-2p)&\quad\text{to three singletons}.
 \end{aligned}
$$
These masses are nonnegative and sum to $p$. A particular singleton receives mass $p^2(1-p)+p(1-p)(1-2p)=p(1-p)^2$. The other capacities are also exact. Scaling down slightly and rounding gives the corresponding three-target assignment below $p/2$, including for nonreciprocal $p$. This contradicts the asserted impossibility of the coverage assignment following Proposition 5.1 of [the source preprint](https://arxiv.org/pdf/2001.08705). Coverage alone is weaker than (1). The single triple can lose its color in one move by Alice.

## 3. Forcing many prescribed appearances in round one

We prove the placement lemma needed here. Its strategy follows the ideas of Proposition 4.1 of Dvořák, Herrman and van Hintum, including the intervention against small sets of possible blockers. We give details because the sets will be chosen using edges incident to the targets, some colors may be discharged by plays on targets, and we need simultaneous validity over palettes.

Fix a set $X$ of a constant number of targets. Outside $X$ let $B_1,\ldots,B_s$ be disjoint bins, where $s$ is fixed. Allow them to depend on the edges meeting $X$, but choose them before exposing the graph on $V\setminus X$. For a fixed $\gamma>0$, suppose each bin has a set of requested colors, one request per color in that bin, with counts $d_i$ satisfying
$$
 |B_i|-2d_i\ge \gamma n .
 \tag{2}
$$
A request is satisfied if its color appears in that bin or anywhere in $X$. It then stays satisfied until the round ends.

**Lemma 3.** With high probability, uniformly in the requests satisfying (2), Bob can satisfy them all by the end of round one, or win earlier.

*Random graph facts.* Take an integer $L>100(s+1)/\gamma$ and put $M=(s+4)L$. For $D\subseteq V\setminus X$ let $C(D)$ be the vertices outside $D\cup X$ with no neighbor in $D$. There are constants $\rho>0$ and $K$ such that with high probability

1. $|B_i\cap C(D)|\ge 3\rho n$ for all $i$ and $1\le |D|\le M$.
2. No set $U\subseteq V\setminus X$ of size at least $\gamma n/2$ admits $K$ mutually disjoint such $D$ with $|U\cap C(D)|\le2\rho n$ for each.

Indeed put $q=1-p$ and take $\rho=\gamma q^M/100$. For the first fact use a binomial lower tail and a union bound over polynomially many sets, conditional on the exposed edges. For the second, fix $U$ and a proposed disjoint tuple $D_1,\ldots,D_K$. Remove their union from $U$, leaving at least $\gamma n/3$ vertices for large $n$. For each $D_j$ the count there has expectation at least $\gamma n q^M/3$, with lower-tail probability $\exp(-c n)$ for some $c=c(p,M,\gamma)>0$. These tests use disjoint edge sets. Union bound over at most $2^n n^{O(MK)}$ choices, taking $K$ fixed with $cK>\log 2+1$. Both failure probabilities are exponentially small, so the facts are available simultaneously for polynomially many choices of targets and associated bins.

*Strategy.* We may assume the game has not already ended. If a needed uncolored vertex cannot be legally colored at all, Bob can win by selecting it. Call a bin active when some request there is outstanding. Write $U_i$ for its uncolored vertices. For each color $c$ with any outstanding request let $r_c$ be its current number of occurrences and $h_c$ its number of satisfied requests. Track the integer
$$
 d(c)=r_c-Lh_c.
$$
The tracking ends when the last request of $c$ is satisfied. A service of $c$ is placement in any bin with an outstanding request for it. It decreases $d(c)$ by at least $L-1$ or ends tracking.

For an active bin a set $D$ of size 1 through $M$ outside $X$ is a threat if every already colored member has a color still requested there, and
$$
 |U_i\cap C(D)|\le 2\rho n .
$$
This permissive definition even allows distinct colors on members of $D$. A job to clear such a threat makes every member of $D$ colored with a color no longer requested in this bin. For each member, if uncolored, color it legally in any way. If its color is still requested there, service it in this bin. Skip work Alice has already done, and stop if the bin becomes inactive. Thus at most $2M$ working turns are needed, excluding interruptions. The job persists until finished, even if the original threat has ceased to qualify.

Bob uses these rules in order, dropping finished work for free.

1. If some $d(c)\ge3L$, service such a color.
2. Continue a pending job, or start one if any threat exists.
3. If some $d(c)\ge L$, service such a color.
4. Service an arbitrary outstanding request, choosing the bin where Alice just played whenever it is active.

After all requests are satisfied any legal moves suffice. A job selected at rule 2 that finishes immediately is discarded before reconsidering the rules. A new threat in an active bin always requires some work.

*Verification.* The following bounds apply to every prefix while requests remain. They can be used up to a first attempted service failure, loss of the size bound $|U_i|\ge\gamma n/2$ in an active bin, or threat with $|U_i\cap C(D)|<\rho n$. We show none of those events can occur.

Jobs for one bin use disjoint sets, since every member of a completed job has a permanently settled color for that bin. At the start of the latest such job, all earlier job sets still have at most $2\rho n$ common available nonneighbors by monotonicity of $U_i$. Fact 2 therefore bounds the total working turns on all jobs by $J=2MsK$. This argument needs the bin size only at job starts.

At a Bob decision the sum of $(d(c)-3L+1)_+$ is at most 2. Indeed if positive, rule 1 removes at least one unit and Alice can add at most one. If zero, two plays can add at most two. This includes the first decision after Alice's first move. Thus $d(c)\le 3L+1$ and any still requested color occurs at most $M$ times, since $h_c\le s-1$.

To bound interruptions let $\Phi=\sum_c(d(c)-L+1)_+$ and $\Psi=(\Phi-1)_+$. At the first decision both vanish. Include the subsequent Alice turn, if any, in each comparison. Rule 3 cannot increase $\Phi$, and rule 4 leaves it at most one from an initial zero because the service itself does not increase it. Neither increases $\Psi$. A job turn adds at most two to $\Psi$. Rule 1 starts from $\Phi\ge2L+1$ and removes at least $L-1$ units before Alice moves, so it decreases $\Psi$ by at least $L-2$. Thus there are at most $2J/(L-2)$ rule 1 turns.

Every service under rules 1 or 3 concerns a color used at least $L$ times. There are at most $n/L$ such colors and at most $s$ services per color. Thus at most $E=J+sn/L$ Bob turns use rules 1 through 3. While a bin is active, each Alice move into it is followed by a rule 4 service there or an exceptional turn, except possibly the most recent move. There are at most $d_i$ rule 4 services there. Counting Bob's moves there as well gives
$$
 |U_i|\ge |B_i|-2d_i-2E-1>\gamma n/2 .
$$
This excludes a first loss of the size bound, because all jobs started previously were bounded using Fact 2.

Finally a set of possible blockers with at most $2\rho n$ compatible vertices was initially above $3\rho n$. The color condition for a threat can only be lost over time. Hence if it remains a threat, from the first Bob decision with that threat until now all Bob turns have been job turns or rule 1 interruptions. Their total is bounded independently of $n$. The compatible pool drops by at most two between decisions and cannot fall below $\rho n$. The same conclusion holds between decisions for large $n$. A color to be serviced has all its occurrences outside $X$, and if nonempty their set is a possible blocker set of size at most $M$. Thus there is always a compatible uncolored vertex in the requested bin, by the threat bound or by being above its threshold. With no occurrences, use the size bound. This excludes a first failure. At round end no bin can still be active by the size bound. $\square$

## 4. Bob's attack

It suffices to treat $0<\varepsilon<b$ and positive palettes. With zero colors Alice has no first move. Choose a fixed $l$ and a feasible solution of (1) of mass greater than $b-\varepsilon/3$. Scale it by a fixed factor strictly below one, retaining mass greater than $b-\varepsilon$. For each pattern take the integer part of $n$ times its scaled mass. For large $n$ the resulting list has at least $\lfloor (b-\varepsilon)n\rfloor$ entries. For any allowed $k$ keep any $k$ of them, assigning one to each color.

Choose $l$ vertices $X$ forming a clique. Such a clique exists with high probability, by testing disjoint groups of $l$ vertices. Each cell
$$
 A_I(X)=\{v\notin X:N(v)\cap X=I\},\qquad \varnothing\ne I\subseteq X,
$$
has size $2w_I n+o(n)$ simultaneously over all choices of $X$ with high probability. This follows from a binomial tail bound with, for instance, tolerance $n^{2/3}$, and a union bound. A color requests one occurrence in this cell per copy of $I$ in its pattern. The total requests for a cell are at most $(w_I-a)n$ for a constant $a>0$ by the scaling and finiteness of the cells.

Split each cell by vertex label into $H=\max(2,l)$ bins of sizes differing by at most one. For each color put its requests in this cell into distinct bins with the fewest requests so far. The counts continue to differ by at most one, since all lower counts are incremented before any higher counts. Thus (2) holds for some fixed $\gamma>0$ for all bins. The random graph facts for Lemma 3 hold simultaneously for all these choices of $X$, since the partition for any fixed $X$ uses only its incident edges. Apply Lemma 3.

Unless Bob has already won, at round end each color either occurs on the clique, hence is seen by every target in its closed neighborhood, or appears on at least two distinct vertices touching $X$ whose neighborhoods cover $X$. All targets are frozen. Alice cannot play one of them. If she has a legal move, the old color at the vertex she plays still occurs in the closed neighborhood of at least one target, since at least one witness remains. That target stays frozen and Bob wins by selecting it. This proves the first half of Theorem 1.

## 5. Alice's defense

Fix $k=\lceil (b+\varepsilon)n\rceil$. Choose $t\ge2$ so large that the bound $1/(2m)+u_t$ in Section 2 is below $b+\varepsilon/8$. For every $X$ of size $1$ through $t$ the cell estimates from Section 4 hold simultaneously. We use two additional facts.

**Scarcity of nearly frozen vertices.** Take a fixed subpalette $Q$ of size at least $cn$, $c>0$. With high probability, for every partial coloring by the $k$ colors, at most $D\log n$ vertices miss at most $\beta n$ colors of $Q$ in their closed neighborhoods, for constants $D,\beta>0$. Indeed fix the partial map and a test set of $\lceil D\log n\rceil$ vertices. Discard colors appearing on the test set and colors of multiplicity greater than $\lceil4/c\rceil$. At least $cn/2$ colors of $Q$ remain, possibly including absent ones. For each test vertex and each retained color the probability of missing it is at least $(1-p)^{\lceil4/c\rceil}$. These events are independent over all such pairs by the disjointness of the edge sets examined. Taking $\beta$ sufficiently small, the probability of the test set witnessing failure is at most $\exp(-a n\lceil D\log n\rceil)$ for a constant $a>0$. Union bound over at most $(k+1)^n n^{\lceil D\log n\rceil}$ choices and take $D$ sufficiently large. This proof does not require propriety.

**Balance.** In round one Alice can guarantee that Bob plays at most $|A|/2+o(n)$ times in every cell $A=A_I(X)$ above, even with $O(\log n)$ prescribed overrides of her choice of vertex. Assign weight
$$
 \exp(\lambda(B_A-A_A)),\qquad \lambda=\sqrt{(\log n)/n},
$$
where $B_A,A_A$ count Bob and Alice moves in $A$. Alice chooses an unplayed vertex maximizing the sum of weights of sets containing it. If the maximum is $W$ then the total weight falls by $(1-e^{-\lambda})W$, and Bob increases it by at most $(e^\lambda-1)W$, since weights have only fallen and his vertex was available to Alice. Hence per pair of moves the total grows by a factor at most $1+O(\lambda^2)$. An override costs a factor at most $e^\lambda$. The initial sum is polynomial in $n$ and so is the final one, proving the desired bound.

Choose constants $\eta,\delta>0$ with $\eta+2\delta<\varepsilon/4$, $\eta<b$, $\delta<1/4$. Use scarcity both for the full palette and for a fixed subpalette of $\lfloor\eta n\rfloor$ colors called small, taking common constants. In round one override the balancing rule whenever an unplayed vertex misses at most $\beta n$ colors of the full palette, playing such a vertex. Use a small color whenever possible, otherwise any legal color. All missing counts are nonincreasing during this round, so each type of exception occurs on at most $O(\log n)$ vertices by applying scarcity to the coloring at the end of any prefix. In particular no unplayed vertex can run out of colors. To fall from just below $\beta n$ to zero takes at least $\beta n-O(1)$ moves, and in that interval every Alice move would be an override. Thus balance holds and Alice uses at most $\eta n+O(\log n)$ distinct colors.

**Round two.** Consider any Alice turn during the first $\lfloor\delta n\rfloor$ moves. Let $F$ be the set of frozen unplayed vertices. For any nonempty $X\subseteq F$ of size $l\le t$, discard the following colors.

* All colors played by Alice in round one.
* The old and new colors at every step so far in round two.
* Colors now on $X$.

At least $(b+\varepsilon/2)n$ colors remain for large $n$. Their occurrences are unchanged from round one, on unplayed vertices outside $X$ played by Bob in round one. For each such color the occurrences touching $X$ give a cover of $X$. Each block $I$ occurs at most $w_I n+o(n)$ times across all covers by balance. The $o(n)$ errors can be removed after dividing counts by $n$ by scaling the resulting masses by $1-o(1)$, since all finitely many $w_I$ are positive.

If $|F|\ge t$, choose $t$ of them. Each cover can be reduced to at most $t$ blocks by keeping a witness per target. This contradicts the bound for the relaxation in Section 2, which allows single blocks. Thus $|F|<t$.

If $F$ is nonempty take $X=F$. At most $(b+o(1))n$ retained colors can have two or more occurrences touching $X$. Indeed, trim their covers as before, keeping one additional occurrence when only one was retained, to obtain patterns in (1). Thus at least $\varepsilon n/3$ retained colors each have exactly one occurrence touching $F$. This vertex is adjacent to all of $F$, is unplayed and is outside $F$. These vertices are distinct. By scarcity Alice can choose one that itself misses more than $\beta n$ colors. If $F$ is empty she can simply choose any unplayed vertex missing more than $\beta n$ colors, which exists since at least $(1-\delta)n$ vertices remain unplayed.

Alice uses a missing color, excluding the unique missing color of each vertex missing exactly one color in its closed neighborhood before the step. These exclusions number only $O(\log n)$ by scarcity. Her move makes every member of $F$ miss the erased color. No previously unfrozen vertex becomes frozen, since only one color can be added and the last missing colors were excluded. Thus Bob can legally play any unplayed vertex. The argument applies again after any legal reply, proving the second half of Theorem 1. $\square$

## 6. A restriction on any successful defense in the eternal game

Here we address reintroduction, the obstacle identified at the end of Section 5 of the source. The next result does not assume that Alice uses few colors. It shows that she must concentrate some particular color at least to a logarithmic scale in a prescribed region. Set $q=1-p$.

**Theorem 4.** Fix $0<a<1$ and $0<\varepsilon<p/2$. With high probability for every positive $k\le(p/2-\varepsilon)n$ Bob has the following strategy. He announces two adjacent targets $x,y$ and a set $S$ of colors before play. Put $D=V\setminus(N[x]\cup N[y])$. Bob wins by the end of round two unless, in round one, Alice plays some color of $S$ on more than
$$
 h=\lfloor(1-a)\log_{1/q} n\rfloor
$$
vertices of $D$. Bob never needs to play a color of $S$ in $D$ in round one.

In particular, any winning Alice strategy below the source's upper bound by a fixed linear amount must handle this attack by producing such a concentration, even though the colors to which the restriction applies are given in advance.

*Preparing the colors.* We may suppose $k\ge bn/2$ by Theorem 1 (use $S$ empty for smaller palettes). Take $|S|=\lfloor pk\rfloor$ and let $T$ be its complement, of size at least $qbn/2$. For $X=\{x,y\}$ let $I$ be the common neighbors outside $X$ and let $A,B$ be the two cells seeing exactly one target. With high probability adjacent targets exist and for all choices we have
$$
 |I|=p^2 n+o(n),\qquad |A|,|B|=pq n+o(n).
$$
Select $R_0\subseteq I$ of size $\lfloor p\varepsilon n/2\rfloor$ by vertex label. Request every color of $S$ in $I\setminus R_0$, and every color of $T$ in both $A$ and $B$. Colors on $X$ still discharge requests. The three bins have linear slack in (2) since $2|S|\le(p^2-2p\varepsilon)n$ and $2|T|\le(pq-2q\varepsilon)n+2$.

We use a slight refinement of Lemma 3 to keep Bob from placing colors of $S$ in $D$. Use scarcity for $T$ from Section 5. The constants can be taken uniformly for $bn/2\le k\le n$ by a union bound, taking the first $\lfloor pk\rfloor$ colors as $S$. Insert the following priority just below rule 1, continuing it even after all requests are satisfied. If an uncolored vertex of $D$ misses at most $\beta n$ colors of $T$, play one such vertex using a legal color of $T$. On any other play in $D$ also use a legal color of $T$. No service ever requires a vertex of $D$.

To verify this refinement, until a first failure the number of inserted turns is $O(\log n)$ by monotonicity and scarcity. In the proof of Lemma 3, count them along with job turns, replacing $J$ by $J+O(\log n)$ in the estimates after the bound on jobs. They can add at most two units to the potentials per pair of plays and begin with zero excess above $3L-1$. The bound on multiplicities is unchanged. Rule 1 now occurs $O(\log n)$ times, and the compatible pool can still lose only $O(\log n)$ vertices while a threat persists. All size bounds still hold. Finally no uncolored vertex in $D$ can lose all colors of $T$. After its missing count first reaches $\beta n$ up to rounding, this would take $\beta n-O(1)$ more moves, during which each Bob turn would have to be either rule 1 or an inserted turn. This proves the refinement, including the portion after the requests are finished.

*Reserves.* Suppose Alice satisfies the stated cap and the game reaches round two. Ignore colors present on $X$. For every remaining color of $T$ mark witnesses in $A$ and $B$, one in each. For each remaining color $c$ of $S$ mark one witness $v_c$ in $I\setminus R_0$. Let $R$ be $I$ minus the marked common witnesses. Thus $R_0\subseteq R$ and
$$
 |R|\ge |S|+p\varepsilon n
$$
for large $n$. Write $D_c$ for the vertices of $D$ colored $c$. These sets are disjoint and have size at most $h$. We claim an injection $c\mapsto r_c\in R$ for the marked colors of $S$, such that $r_c$ has no neighbor in $D_c$.

Here is a simultaneous Hall argument, conditional on the edges at the targets. The bipartite edges between $I$ and $D$ are still independent. For $j$ fixed disjoint blocker sets of size at most $h$ in $D$ and a fixed $U\subseteq I$ the probability that **no** vertex of $U$ is compatible with **any** of those sets is at most
$$
 (1-q^h)^{j|U|}\le \exp(-n^{a-1} j|U|).
$$
For $1\le j\le |R_0|/2$, a Hall violation implies such an event on $U$ formed by deleting at most $j$ vertices of $R_0$. There are $\exp(O(j\log^2 n))$ choices including the blocker sets, while the probability is $\exp(-\Omega(j n^a))$. For $j>|R_0|/2$ a violation implies such an event on a subset of $R$ of size at least $p\varepsilon n$. Allow all $2^n$ choices of $U$ in addition to the blocker sets. Again the failure probability is summable over $j$ and all choices of targets. This yields the injection even for adaptively produced colorings.

*Playing round two.* At the outset both targets are frozen. As long as they remain frozen at the start of each Alice turn, neither can be played by Alice. Unless Bob can immediately win, Alice must erase the old color of her move simultaneously from both closed neighborhoods. No other color can disappear. Thus she must play the unique occurrence of that color in their union, necessarily a common neighbor. A color on the targets or with two marked witnesses cannot be erased this way while those witnesses persist. So her move must be at an unplayed marked $v_c$.

Bob changes $r_c$ to $c$. Indeed, by induction all Alice moves so far have been at marked witnesses and all Bob moves at distinct matched reserves. Thus $r_c$ is unplayed. The only remaining occurrences of $c$ are in $D_c$, so the assigned move is a genuine legal change. It deletes no marked witness, and both targets are again frozen. The restored color now has a witness on a played vertex and cannot be erased this round. This proves the induction. The number of restorations cannot exceed $|S|$, and the two targets remain unplayed throughout, so Bob wins in this round. $\square$

The unrestricted case permits Alice to build larger outside color classes. The matching proof uses $n q^h\ge n^a$ and provides no guarantee when a single outside class blocks all the available common vertices. Nor does the existence of a logarithmically large class by itself prove that Alice can survive. Conjecture 1.3 remains open here.

## Reference

V. Dvořák, R. Herrman and P. van Hintum, [*The eternal game chromatic number of random graphs*](https://arxiv.org/abs/2001.08705), especially Propositions 2.1, 4.1 and 5.1.
