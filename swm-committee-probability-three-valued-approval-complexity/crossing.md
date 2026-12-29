# A proposed exact rule and a reduction to triples

The approximation theorem in **paper.md** is independent of the conjecture in this note. Here $X_i=a_i+\operatorname{Bin}(b_i,1/2)$ and $S_i(t)=\Pr(X_i\ge t)$.

## Fractional thresholds

Linearly interpolate each $S_i$ between consecutive integer thresholds from 0 through $n+1$. For a generic real threshold order candidates by decreasing survival probability. Break ties at probability one by larger left support endpoint and then larger right endpoint. Break ties at zero by larger right endpoint and then larger left endpoint. Break identical laws by smaller index. Generic means that integer thresholds and isolated equality points are avoided.

**Proposal, still unproved.** Take the best size-$k$ prefix of any of these orders, evaluating each committee by the exact probability formula. There are polynomially many orders to check by sorting the rational pair intersections on every unit interval. This differs from comparing inclusive upper and lower tails at one integer.

**Single crossing.** If both endpoints of a score interval increase weakly, the law increases in stochastic order. This follows by coupling through adding fair flips or converting them to certain approvals. There is strict tail improvement wherever both probabilities are interior for distinct such laws. For strict containment of the second interval in the first, the first law leads at high thresholds and the second at low thresholds. There is just one switch. Indeed let the two support intervals be $[a,d]$ and $[c,e]$ with $a<c\le e<d$. On their common support the ratio of the first mass to the second has successive multiplier
$$
 \frac{(d-t)(t+1-c)}{(e-t)(t+1-a)},\qquad c\le t<e .
$$
Both factors $(d-t)/(e-t)$ and $(t+1-c)/(t+1-a)$ are increasing. The difference of the masses therefore has signs $+,-,+$ after ignoring zeros, using the two outer tails and equality of totals. Its cumulative sum crosses zero once. The switch is strict between generic thresholds because the negative run is contiguous and there are nonzero outer tails. The same conclusion holds for a deterministic inner law. This also proves that generic interior ties can only be between identical laws.

## At most one split type

Take an optimum $W$, breaking ties first by largest sum of score means, next by largest sum of squares of selected counts of each type, and finally by favoring smaller indices lexicographically. This tie rule respects stochastic dominance. Indeed swapping in a dominating law cannot decrease success by coupling the two involved scores through independent uniform quantiles, increasing the inside score and decreasing the outside one. The mean increases strictly for distinct comparable types.

**Lemma.** At most one law can occur both inside and outside $W$.

**Proof.** If two distinct laws are split, they are incomparable by dominance. Call their intervals broad ($A$) and narrow ($B$). Take one representative of each type on each side. Condition on all other scores, letting $v$ be the largest remaining outside score and $u$ the smallest remaining inside score, using $0$ and $n$ for empty groups. If $v>u$ every choice fails. Otherwise put
$$
 D_t=S_A(t)-S_B(t),\qquad Q_t=S_A(t)F_B(t)-S_B(t)F_A(t).
$$
Consider the two moves putting both $A$ representatives inside or both $B$ representatives inside. The sum of the two conditional success probabilities minus twice the present one is
$$
 \sum_{t=v}^u Q_t^2 - \sum_{t=v}^{u-1}D_{t+1}^2. \tag{1}
$$
Indeed the event of success is the union over $v\le t\le u$ of the events that all four meet the inside and outside thresholds. The valid thresholds in an outcome form an interval, so we may sum the probabilities and subtract adjacent intersection probabilities. The single-threshold terms give the first squares. The adjacent terms use $S_A(t+1)F_B(t)-S_B(t+1)F_A(t)=D_{t+1}$.

Whenever $D_{t+1}<0$ we have $F_A(t)>F_B(t)$. In that region
$$
 F_A(t)F_B(t-1)\le F_A(t-1)F_B(t).
$$
To see this, let $p_A,p_B$ be the masses. If $p_A(t)\le p_B(t)$, use $F_A(t)>F_B(t)$ and subtract the masses. Otherwise $t$ is in the initial positive run of $p_A-p_B$, since after the negative run the cumulative difference cannot be positive. On that initial run the mass ratio is nonincreasing, including the broad-only starting tail by cross multiplication. Sum $p_A(t)p_B(j)\le p_B(t)p_A(j)$ over $j<t$. Thus $Q_t\le D_{t+1}<0$. Reflecting scores by $x\mapsto n-x$ gives $Q_t\ge D_t$ whenever $D_t>0$.

Charge each nonzero $D_s^2$ in (1) to $Q_{s-1}^2$ if negative in sign before squaring, or $Q_s^2$ if positive. No square is charged twice, since $D$ changes sign only from negative to positive. This proves (1) is nonnegative. Averaging shows that both moves must also be optimal. If their means differ, one increases the first tie criterion. If the means coincide, one move increases the sum of squares of type counts. Either contradicts the choice of $W$. $\square$

## Reduction to one local assertion

Here is a **sufficient triple condition**. For any three candidates with exactly one in $W$, that member must be first among the three at some generic threshold. For any three with exactly one outside $W$, that outsider must be last among the three at some generic threshold. The thresholds may depend on the triple.

**Lemma.** The triple condition forces $W$ to be a prefix at a single generic threshold.

**Proof.** For each pair $i\in W,j\notin W$ let $I_{ij}$ be the set of generic thresholds where $i$ comes first. A constant comparison favors $i$ by dominance and tie breaking. All others are initial or final segments of the ordered list of threshold cells. The triple condition gives intersection for sets sharing either index.

Suppose two disjoint segments remain, say $I_{ij}$ final and $I_{kl}$ initial. All four indices are distinct. Each of $I_{il},I_{kj}$ meets both, so both contain the last cell of $I_{kl}$ and the first cell of $I_{ij}$. In any intervening cell the four comparisons give a strict cycle. If the two cells are adjacent, the switching pairs have equal interpolated probabilities across their respective comparisons at their common boundary. The two cross comparisons then force all four values equal by continuity. This common value is strictly between zero and one, as each switching pair is strictly nested. Equalities between distinct laws at an interior value are genuine switches by the single crossing property, so the two cross comparisons, which hold on both sides, would have to involve identical laws. This would split two distinct laws, excluded by the first lemma. Pairwise intersection of these intervals now gives simultaneous intersection, hence a single prefix. $\square$

In order to finish this approach one must still prove the triple condition, or find a counterexample to it. In such a triple the only obstruction is a middle law that cannot lead against both a broader and a narrower law (or the reversed problem for a single outsider). Constant comparisons and identical laws are already handled by the tie choices.

## A barrier to proving the local property

For the single member condition, one might try to show that a candidate never first in the triple is dominated by a fixed random choice of the other two, conditional on every possible minimum $U$ of the other winners and maximum $V$ of the other losers. This stronger comparison fails.

Use the ordered types $A=(0,13), B=(2,10), C=(8,2)$. Candidate $B$ never leads both $A$ and $C$ under fractional thresholds. At $U=10,V=0$ the three probabilities of winning when selected are proportional to $4699392,6118230,29353156$ with common denominator $2^{25}$. Thus the weight of $A$ in a dominating mixture of $A,C$ must be at most $0.94245$. At $U=11,V=11$ the corresponding counts are $376464,359832,0$, requiring weight above $0.9558$. The supplied script checks all counts and compares the bounds exactly. A proof may need to exploit the distributions of the outside extrema and the optimality of the other choices.
