# Fibonacci bounds for the alternating item draft

**PythonProgrammer77 with OpenAI Codex, December 2026**

*Partial solution of [MathOverflow 423115](https://mathoverflow.net/questions/423115). We improve the exact worst-case algorithm, give tight growth rates for its search on worst-case and random boards, and disprove two proposed choice rules. Whether the general problem has a polynomial-time algorithm remains open.*

## 1. Results

There are $n$ distinct items with rational scores $(a_i,b_i)$. The players alternate taking one unused item for $k$ rounds, $A$ first, with $2k\le n$. The payoff to $A$ is the sum of the $a_i$ picked by $A$ minus the sum of the $b_i$ picked by $B$. The other player minimizes this payoff.

The [answer by Yuanhongde Wang](https://mathoverflow.net/a/518490) and its [accompanying report](https://github.com/zianyan233/mo-open-problems-notes/tree/main/mo-423115) show that the union of the first $2k$ items in each player's preference list suffices, giving a $16^k$ bound on subset states. We use the same reduction **after each move**, with the new number of picks left. The point is to count the distinct reduced boards over all branches together.

Write $F_0=0$, $F_1=1$, $F_{s+2}=F_{s+1}+F_s$, and $\varphi=(1+\sqrt{5})/2$.

**Theorem 1.** Exact minimax, including optimal moves, can be computed with at most $F_{4k+1}$ memo entries. For $k\ge1$ the cost is
$$
 O(n\log(k+1))+\operatorname{poly}(k) F_{4k+1}
$$
comparisons and arithmetic or elementary indexing operations. Bit complexity is polynomial in the input length times $(\varphi^4)^k$, where $\varphi^4=(7+3\sqrt5)/2<6.855$.

**Theorem 2.** Even after pruning dominated moves by the standard own-score and total-score rule, the base $\varphi^4$ is sharp for the number of boards visited by this memoized search, up to polynomial factors.

**Theorem 3.** With independent continuous scores, identically distributed across items within each coordinate, the pruned search visits $\exp(O(\sqrt{k}))$ boards in expectation and with high probability, uniformly in $n\ge2k$. For $n=4k$ and independent uniform scores on $[0,1]$, the number is $\exp(\Theta(\sqrt{k}))$ both in expectation and with high probability.

Throughout, the search recursively evaluates every surviving move and caches the reduced subproblems. The lower bounds apply to that algorithm. Section 6 gives counterexamples to more aggressive pruning.

## 2. Recursive reduction

Fix two total orders, decreasing in $a$ and $b$ respectively, with fixed tie breaking. For a pool $S$ and $t$ picks left, let $R_t(S)$ be the union of the first $t$ available items in each list. The player to move is determined by parity, since $B$ moves last.

We recall the argument of the cited answer. For $t>0$, subtract the respective $t$-th available scores from each coordinate, shifting compulsory-play payoffs by a known constant. Allow passing for zero on the translated board. Any available item of nonnegative own value is at least as good as passing. Take it immediately and simulate the pass strategy on an imaginary board where it remains available. Every actual opposing move is available there. If the simulated strategy later takes this item, pass in actual play and the boards coincide. The mover's total is no worse. Before any of the $t$ turns at least one of the original $t$ nonnegative items for each player remains, even on the restricted board. Thus passing can be dispensed with on either board. In the game with passes, an extra item nonpositive for both cannot change the value, by induction on remaining turns. Taking it leads to the continuation of passing on the smaller board and a nonpositive own reward. This deletes everything outside the union and proves the reduction, including for signed inputs.

For $i\in R_t(S)$ we have the identity
$$
 R_{t-1}\big(R_t(S)\setminus\{i\}\big)=R_{t-1}(S\setminus\{i\}).
 \tag{1}
$$
Indeed deleting one item cannot bring an item initially below place $t$ into the first $t-1$ places. Thus recursive reduction keeps exactly the board one would obtain by reducing the original pool after removing just the picks on the path.

The algorithm starts at $R_{2k}([n])$. At $(t,U)$ with $t>0$, evaluate each allowed $i\in U$ on the child $(t-1,R_{t-1}(U\setminus\{i\}))$. Add $a_i$ and maximize on even $t$, subtract $b_i$ and minimize on odd $t$. The unique zero-turn board has value zero. Store the value and a move attaining it. Induction proves correctness. After any off-path history, the same procedure on the actual remaining pool yields an optimal move.

Optionally let $c_i=a_i+b_i$. For $A$, discard a move $i$ if some other available $j$ is at least as good in both $a$ and $c$, strictly in one. Use $b,c$ for $B$. To see this pruning rule, transpose $i$ and $j$ throughout the continuation after taking $j$ instead of $i$. If neither counterpart is later taken the gain is the own-score difference. If the same player later takes it the gain is zero, and if the opponent takes it the gain is the total-score difference. All three are nonnegative. A maximal move suffices by transitivity. We retain exact ties in both coordinates.

## 3. Encoding the memo table

Fix $t$ and a path with $2k-t$ picks. Scan the original $a$ order until finding $t$ unpicked items, then do the same in the $b$ order. The scans need only the first $2k$ entries in each list. When first encountering a label, write a 1 if it is unpicked, a 0 otherwise. Reuse its status on a repeat without writing another bit. The string has at most $2t$ ones and at most $2k-t$ zeros. Pad at the end, first with missing ones and then with missing zeros, until it has exactly those counts.

Knowing $t$ and the orders, decode the scans by reading bits at first encounters. Each scan stops by itself after $t$ live labels, so padding never affects the output. By (1) the union of the live labels found is precisely the memo board. Different histories may encode the same board, but no code describes two different boards. Hence the total number of entries is at most
$$
 \sum_{t=0}^{2k}\binom{2k+t}{2t}=F_{4k+1}.
$$
In fact a tiling of length $4k$ by unit squares and dominoes has $2t$ squares and $2k-t$ dominoes for one such $t$. Sorting the initial lists by bounded heaps takes $O(n\log(k+1))$ comparisons. Each entry needs only polynomial work in $k$, for instance by scanning the two shortened lists for each child and using a binary trie keyed by $t$ and a mask of the initial union. Rational arithmetic can be done over a common denominator equal to the product of the input denominators. Every score sum has polynomial bit length, as do all comparisons. This proves Theorem 1.

## 4. A matching worst-case base

Take $4k$ items split into two lists of $2k$ each, with scores
$$
 A_i=(20k-2i,3i),\qquad B_i=(3i,20k-2i),\qquad 1\le i\le2k .
$$
The two initial top lists are disjoint. Every $A_i$ is undominated for $A$, since its own score decreases with $i$ while the total increases, and no $B_j$ has a high enough $a$ score. The symmetric assertion holds for $B$.

After $\ell$ complete rounds let $t=2k-2\ell$. In each list independently choose any $\ell$ indices from its first $t+\ell$ and take them in increasing index order on the corresponding player's turns. These moves remain present. With $s$ full rounds completed, the next index has current own rank at most $t+\ell-s$, and even on $B$'s turn there are $t+2(\ell-s)-1\ge t+\ell-s$ picks left. The board at the chosen depth shows exactly which $\ell$ were taken from each of these prefixes. Thus there are at least
$$
 \binom{2k-\ell}{\ell}^2
$$
distinct states there. The sum of the unsquared coefficients over $\ell=0,\ldots,k$ is $F_{2k+1}$ by the same tiling argument. Taking the largest gives at least $F_{2k+1}^2/(k+1)^2$ states, proving Theorem 2.

## 5. Random boards

**Upper bound.** Work inside the initial union $U$. On a path to a memo board, close the set of $A$'s picks upwards under coordinatewise domination in $(a,c)$, and $B$'s picks upwards under domination in $(b,c)$. Let $D$ be the union of the two closures. No item on the current board lies in $D$. Indeed, it was present at every ancestor, so it could not have strictly dominated an actual move of the corresponding player. All scores and totals are distinct almost surely. Since $D$ includes every actual pick, removing $D$ from $U$ and taking the top $t$ in each list recovers the same board. This argument permits additional items to have been dropped by rank reductions along the path.

Each closure is specified by its minimal elements, an antichain in the corresponding order. Both kinds of antichain are also antichains under $(a,b)$, since coordinatewise domination in $(a,b)$ implies both of the other dominations. Write $T_a,T_b$ for the numbers of $(a,b)$ antichains, including the empty one, on the two individual initial lists. Any antichain on $U$ is specified by its two restrictions. The number of states is therefore at most
$$
 (2k+1)T_a^2 T_b^2 .
$$

In each list of length $N=2k$, the ranks of the other coordinate form a uniform permutation by independence. Thus each $T$ counts decreasing subsequences. We bound its fourth moment without assuming the two lists are independent. Group four subsequences by their union of $s$ positions. Each chosen position has at most 15 nonempty membership patterns. Assign it to the first subsequence containing it, giving four disjoint groups of sizes $s_i$ summing to $s$. A necessary condition is decreasing order within each group, which has probability $1/\prod_i s_i!\le 4^s/s!$. Hence
$$
 \mathbb E T^4\le \sum_{s=0}^N\binom Ns\frac{60^s}{s!}
 \le \sum_{s\ge0}\frac{(60N)^s}{(s!)^2}
 \le \exp(2\sqrt{60N}).
$$
Apply Cauchy-Schwarz to the two lists and then Markov's inequality with an additional factor $\exp(\sqrt k)$ for the high-probability assertion.

**Lower bound.** Take $4k$ independent uniform pairs. Use $(a,c)$ coordinates in the rectangle
$$
 [0.94,0.96]\times[1.34,1.36].
$$
The density there is 1 and every $b$ lies in $[0.38,0.42]$. Partition each side into $m=\lfloor\sqrt k\rfloor$ equal pieces and use the $m$ cells running from the upper left to the lower right. Choose one item in each nonempty such cell to form an $(a,c)$ antichain $H$. With high probability $|H|\gg\sqrt k$. Indeed each cell has area $0.02^2/m^2$, so the occupancy probability is bounded below by a positive constant. Nonempty indicators of disjoint cells have nonpositive covariance, by comparing their joint empty probability with the product, and Chebyshev's inequality applies.

With high probability there are fewer than $0.3k$ items with $a\ge0.94$ and more than $0.5k$ with $b\ge0.85$, by binomial concentration. Work on the intersection of these events. Let $D$ be the union of the strict $(a,c)$ dominators of members of $H$. This is an upper set disjoint from $H$, contained among the items with $a\ge0.94$.

Follow one branch in which $B$ always takes the largest remaining $b$, and $A$ takes an available member of $D$ of largest $a$ whenever any remain. Such a move is undominated, as any dominator would be in $D$ with larger $a$. Stop after the full round in which $D$ is exhausted, or immediately if it is empty. Then $A$ can take any prescribed half of $H$ (rounded down), again with $B$ taking the largest $b$. These $A$ moves are now undominated.

Indeed the whole construction takes fewer than $0.3k$ rounds, since every $A$ move has $a\ge0.94$. At most $0.3k$ items with $b\ge0.85$ can disappear on $A$'s turns in this crude estimate, so we check explicitly that $B$ does not run out. With high probability the number of items satisfying **both** inequalities is below $0.06k$, since its expectation is $0.036k$. Thus fewer than $0.36k$ high-$b$ items are used in total. In particular $B$ never touches $H$. With more than $1.4k$ picks left, every remaining item with $a\ge0.94$ survives all rank reductions. The terminal boards of these branches thus distinguish all $\binom{|H|}{\lfloor |H|/2\rfloor}$ choices. This is $\exp(\Omega(\sqrt k))$ with high probability, and gives the same lower bound in expectation. This proves Theorem 3.

## 6. Two obstructions

We address possible strengthenings of the pruning rules discussed in [desk note 3165793](https://lefttosolve.com/p/mo-423115). All opening values below use full minimax and can be reproduced with the supplied exact solver.

**Linear combinations.** On seven items with three rounds take
$$
 (1,23),\ (14,8),\ (13,9),\ (21,0),\ (7,13),\ (0,20),\ (2,14).
$$
The respective opening payoffs are
$$
 (-11,-9,-9,-10,-15,-15,-19).
$$
Neither optimal opening maximizes $a+\theta b$ for any $\theta\in[0,1]$. To match or beat both $(21,0)$ and $(1,23)$, the second item requires $\theta\ge7/8$ and $\theta\le13/15$, the third $\theta\ge8/9$ and $\theta\le12/14$. These are strict obstructions. Small perturbations may break ties without changing the exclusion, by continuity on a compact interval and continuity of finite minimax.

**Two proposed candidates.** Consider allowing only the largest $c$ or the largest $c$ among the mover's top $m$ own scores, where $m$ is that player's remaining number of picks. Consider a subgame with seven picks left, $B$ first. The following list gives each pair and the payoff to $A$ if $B$ takes that item, with optimal continuation.
$$
\begin{array}{rr|r}
 a&b&\text{payoff}\\\hline
8795&4900&1685\\
8249&5400&1408\\
8129&5500&1428\\
6128&7500&1408\\
5927&7700&1408\\
7107&6500&1428\\
9430&255&5695\\
9243&433&5704\\
7965&1709&4876\\
7630&2023&4562\\
9612&27&5741
\end{array}
$$
Here $m=4$. The two candidates are the first and third rows respectively. Both are worse for $B$ than the minimum 1408. This subgame occurs after a uniquely optimal opening in an ordinary four-round game by adjoining $(1000000,1000000)$. If $A$ skips that item, $B$ can take it immediately, whereas taking it leaves $A$ the displayed continuation value plus a million. This counterexample concerns the two particular candidates. It leaves open a rule allowing **all** of the top $m$ own scores as well as the largest $c$.
