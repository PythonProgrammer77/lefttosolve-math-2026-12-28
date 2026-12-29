# Separation of peaks in random labelings of a square

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial solution of [Burdzy's problem 9](https://sites.math.washington.edu/~burdzy/open_mathjax.php) on the square grid with boundary. This paper proof awaits independent review.*

## 1. A lower bound within logarithmic factors of the side length

Give the $n$ by $n$ square grid a uniformly random bijective labeling with $1,\ldots,n^2$. A peak has label larger than each neighbor's. Conditional on exactly two peaks, write $\rho_n$ for their graph distance. All logarithms below are natural.

**Theorem 1.** There are absolute constants $c,b>0$ such that for all sufficiently large $n$,
$$
 \Pr\left\{\rho_n\le\frac{c n}{\log n\log\log n}\right\}
 \le \exp\left(-\frac{b n}{\log\log n}\right).
$$
In particular $\log\rho_n/\log n\to 1$ in probability. This does not decide whether $\rho_n/n$ tends to zero in probability.

Let $Z_1$ be the number of labelings with one peak, and $Z_{\rm far}$ the number with exactly two peaks at distance at least $n/4$. The main counting result is
$$
 \log(Z_{\rm far}/Z_1)\ge c_0 n/\log\log n . \tag{1}
$$
The proof finds a path segment whose vertices occur in a short interval of ranks, and moves the entire segment earlier with exponentially many choices relative to the number of inverse operations. A separate estimate on the first visit to a box reduces the number of intervals we have to consider. Section 6 extends the argument to growing numbers of peaks.

Read labels from largest to smallest, calling the positions ranks $1,\ldots,N$, where $N=n^2$. A vertex is a peak exactly when it has no earlier neighbor. The one-peak orders are precisely the orders with all prefixes connected. More generally, tracing earlier neighbors from any vertex gives a path from a peak to that vertex in strictly increasing ranks.

The question for the ordinary square appears in Burdzy's list. [Burdzy and Pal](https://arxiv.org/abs/1606.08025) discuss several related models, including a conjecture for the torus. The strategy of comparing near pairs with the one-peak count, together with the short-path insertion estimate, appears in Harry-Jing's LeftToSolve note 3056574 on [this problem](https://lefttosolve.com/p/burdzy-twin-peaks-grid). The new input here is the large lower bound for separated pairs. We give all counting details below.

## 2. Moving a path segment

Suppose an order on a graph of maximum degree $\Delta$ has a path of $k$ vertices in increasing ranks inside an integer interval $[a,a+m)$ with $a\ge 16$ and $m\le a/(4\Delta)$. Assume that every path vertex has distance at least two from every old peak.

Fix one such path deterministically for each input under consideration. Remove the path vertices and reinsert them in their path order, the first at rank 2, the rest in any $k-1$ chosen positions from $3,\ldots,a-1$. Leave all other vertices in their original relative order.

Each path vertex advances relative to the other vertices or keeps the same comparisons. In fact all its new predecessors outside the path belonged to the first $a-1$ old positions. No stationary vertex loses an earlier neighbor. No old peak acquires one by the distance hypothesis. The first path vertex is a new peak because it is nonadjacent to the vertex of rank 1. Every later path vertex has its predecessor on the path. Thus the number of peaks increases by exactly one.

Each input gives $\binom{a-3}{k-1}$ distinct outputs. Given the output, interval and $k$, start at rank 2 and specify a walk of $k-1$ edges. Then specify the old path ranks in the interval. The path vertices are removed from the output and reinserted at precisely those ranks, in order, recovering the input. The inverse multiplicity is at most
$$
 \Delta^{k-1}\binom{m}{k}.
$$
In the grid we will use $\Delta=4$, $m\le a/16$. For any nonempty family of inputs assigned the same interval, $m\ge k$, and the ratio of outputs to inputs is at least
$$
 \frac{\binom{a-3}{k-1}}{4^{k-1}\binom{m}{k}}
 \ \ge\ \frac1N\left(\frac{a-3}{4m}\right)^{k-1}
 \ \ge\ \frac{3^{k-1}}N . \tag{2}
$$
Here $\binom{m}{k}\le N\binom{m}{k-1}$, and the ratio of the two binomial coefficients of the same lower index is bounded below by the corresponding power, factor by factor.

## 3. A bound on a late first visit

Let $A_j$ count orders with at most $j$ peaks on the grid. Fix a first vertex $p$ and a square subbox $B$ of side $l\ge 4$ disjoint from $p$. Write $I$ for the strictly interior vertices of $B$, of size $h=(l-2)^2$. Pick a fixed ordered list $S$ of $s$ distinct vertices, excluding $p$, that connects $p$ to the perimeter and contains the entire perimeter. Avoid $I$ and require each listed vertex to touch $p$ or an earlier listed one. A shortest path to the perimeter followed by a perimeter traversal works, with $s\le 6n$.

Consider the orders with at most $j$ peaks starting at $p$ and avoiding $B$ in their first $T$ positions. For $T>1+s$ their count is at most
$$
 A_j\, N^s\exp\left(-\frac{h(T-1-s)}{N}\right). \tag{3}
$$
Indeed, move $S$ just behind $p$, in the fixed order. Old positions for the named vertices cost at most $N^s$ possibilities. Every listed vertex now has an earlier neighbor. Every unlisted vertex retains any earlier neighbor it had. The order on the remaining $M=N-1-s$ vertices is a shuffle of two subsequences, the interior $I$ and the rest. At least the first $T-1-s$ terms of this shuffle avoid $I$.

For each pair of subsequences that arises, *all* $\binom{M}{h}$ shuffles following $p,S$ have at most $j$ peaks. This is because the removed perimeter separates the two subsequences, so changing their interleaving cannot affect any comparison on an edge. Different pairs of subsequences give disjoint sets of orders. The fraction of shuffles avoiding $I$ for the first $T-1-s$ terms is at most $(1-h/M)^{T-1-s}$ by sampling without replacement. These observations prove (3), with the event empty if the avoidance is impossible.

Take $l=\lfloor n/8\rfloor$. For each $p$ take the corner box opposite to $p$ in both coordinates. Every vertex of the box is at distance at least $n/2$ from $p$ for large $n$. Taking $T=\lceil C n\log n\rceil$ for a sufficiently large absolute $C$, summing (3) for $j=1$ over $p$, and using $h\ge c_1N$ gives
$$
 \#\{\text{one-peak orders missing their box through rank }T\}
 \le Z_1 e^{-n\log n}. \tag{4}
$$
The cost in (3) is paid only for moving the connecting list. Accounting for the interleavings of the entire interior gives the larger factor in the opposite direction.

## 4. Proof of the separated-pair bound

For every order counted by $Z_1$ outside (4), follow earlier neighbors back from the first vertex in the opposite corner box to the peak $p$. Reverse the path. Its final $\lfloor n/4\rfloor$ vertices are all at distance at least $n/4$ from $p$, by the triangle inequality. All their ranks lie between $\lfloor n/4\rfloor$ and $T$, since every vertex at graph distance $d$ from the sole peak has rank at least $d+1$.

Partition this rank range into consecutive intervals starting with $a=\lfloor n/4\rfloor$. At each stage take $m=\lfloor a/16\rfloor$ positions, shortening only the last interval, and continue at $a+m$. Except at the last interval the starting rank grows by a factor at least $1+1/32$. The number $J$ of intervals is $O(\log\log n)$ since the ratio of the end of the range to its start is $O(\log n)$.

One interval contains at least
$$
 k=\left\lfloor\frac{\lfloor n/4\rfloor}{J}\right\rfloor
$$
vertices from that path segment. The ranks are increasing, so these vertices occur consecutively on the path. Make deterministic choices of path, interval, and $k$ consecutive such vertices. At least $Z_1/(2J)$ orders are assigned a common interval by (4). Apply (2) to that family. The new peak is at least $n/4$ from the old one, whence
$$
 Z_{\rm far}\ge \frac{3^{k-1}}{2JN} Z_1.
$$
As $k=\Omega(n/\log\log n)$ this proves (1). The output orders used here even have their peaks at ranks 1 and 2.

## 5. Inserting a short connector

Suppose an order with $j+1$ peaks has two of them at distance at most an integer $D$. Specify such an ordered pair $p,q$, and use a fixed shortest path for that pair. Move $p$ to rank 1 and the other vertices of the path immediately after it, in path order up to $q$. Every path vertex except $p$ now has an earlier neighbor. No vertex outside the path loses an earlier neighbor, so at most $j$ peaks remain. Specifying the ordered pair and the old ranks of all path vertices recovers the original order. Hence
$$
 \#\{\text{orders with }j+1\text{ peaks and a pair at distance }\le D\}
 \le N^{D+3} A_j . \tag{5}
$$
For $j=1$ divide (5) by the total two-peak count, which is at least $Z_{\rm far}$. Since $\log N=2\log n$, (1) proves Theorem 1 by taking $D=\lfloor c n/(\log n\log\log n)\rfloor$ with $c<c_0/4$. The logarithmic convergence follows from the deterministic diameter bound $2(n-1)$.

## 6. More peaks

The same mechanism gives a minimum-distance estimate when the number of peaks grows. For an integer $j=j(n)\ge1$, write
$$
 H=1+\log j+\log\log n,\qquad R=\frac{n}{\sqrt j\,H}.
$$

**Theorem 2.** Assume $R/\log n\to\infty$. For a uniform labeling conditioned on exactly $j+1$ peaks, let $\rho_{\min}$ be the minimum pair distance. For absolute $c_2,c_3>0$ and sufficiently large $n$,
$$
 \Pr\{\rho_{\min}\le c_2 R/\log n\}\le e^{-c_3 R}.
$$
For instance if $j=n^{\beta+o(1)}$ and $0\le\beta<2$, the logarithm of the minimum distance divided by $\log n$ converges in probability to $1-\beta/2$. The matching upper bound in the exponent follows by partitioning the grid into $\lfloor\sqrt j\rfloor^2$ rectangles of side lengths at most $\lceil n/\lfloor\sqrt j\rfloor\rceil$.

**Proof.** Put $l=\lfloor n/(10\sqrt j)\rfloor$, which tends to infinity. In each coordinate take $\lfloor n/(3l)\rfloor$ consecutive disjoint intervals of length $3l$, ignoring the remainder. There are more than $j$ product boxes. For an order counted by $A_j$ at least one product box contains no peak. Its central square $B$ of side $l$ is at distance at least $l$ from every peak.

Set
$$
 T=\min(N,\lceil C' j n\log n\rceil)
$$
with an absolute constant $C'$ large enough. For $T=N$ every box is hit. Otherwise $h=(l-2)^2\ge N/(400j)$ for large $n$, so (3) and a union bound over at most $N^2$ choices of $p,B$ show that all but at most half of $A_j$ hit their chosen box by rank $T$. For this use only boxes avoiding the first vertex. All counts in (3) allow up to $j$ peaks even if moving the perimeter list destroys some peaks.

Trace back from the first hit to any ancestral peak as before. The last $\lfloor l/2\rfloor$ vertices have distance at least $l/2$ from every peak. Their ranks are at least $\lfloor l/2\rfloor$ because every vertex has a path back to some peak. Starting the partition there takes $O(H)$ intervals, as $T/l=O(j^{3/2}\log n)$. Thus $k=\Omega(R)$ consecutive vertices fit in one interval. Applying (2) to a common interval as in Section 4 gives
$$
 A_{j+1}\ge e^{c_4 R} A_j
$$
for an absolute $c_4>0$, since the logarithmic losses are $O(\log n)=o(R)$. This also proves existence of orders with exactly $j+1$ peaks. Their count is $A_{j+1}-A_j$. Applying (5) with $D=\lfloor c_2 R/\log n\rfloor$ and $c_2<c_4/4$ proves Theorem 2.

## 7. Remaining gap

There are two losses in the two-peak estimate. The path counting step uses one of $O(\log\log n)$ rank intervals. The short connector costs $O(\log n)$ in the logarithm of its multiplicity per unit of distance. In particular, an exponential gain in (1) of the form $\exp(cn)$ by itself would still leave a logarithmic gap through (5). The present argument is compatible with both answers to Burdzy's question.
