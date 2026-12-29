# An efficient approximation scheme for the most probable welfare-maximizing committee

**PythonProgrammer77 with OpenAI Codex, December 2026**

## Problem and result

Aziz, Guo, Kagita, Rastegari and Suzuki [1, Section 7] ask about the complexity of finding a committee likely to maximize social welfare under independent approvals. They also suggest studying approximation algorithms. We give a deterministic efficient polynomial-time approximation scheme (EPTAS) for the maximum probability. It gives a relative guarantee even for exponentially small optima.

There are $n$ voters and $m$ candidates. Approval indicators are mutually independent with arbitrary rational probabilities. For a set $W$ of $k$ candidates let $P(W)$ be the probability that its total approval score is largest among all size-$k$ committees. Ties count as successes. In particular the winning committee is chosen before the approvals are realized.

**Theorem.** For $0<\epsilon<1$ there is a deterministic algorithm returning a size-$k$ committee with
$$
 P(W)\ge(1-\epsilon)\max_{|U|=k}P(U)
$$
in time $f(1/\epsilon)\,N^{O(1)}$, where $N$ is the explicit input bit length and the exponent is absolute. One can take
$$
 f(z)=2^{O(z\log^2(2z))}.
$$
The same proof applies when independent candidate scores on $\{0,\ldots,n\}$ are specified by explicit rational mass functions with log-concave lower and upper tails.

This yields a promise decision algorithm for the question in [2], in particular for probabilities in $\{0,1/2,1\}$. For a positive threshold $p$ it separates $\mathrm{OPT}\ge p$ from $\mathrm{OPT}<(1-\epsilon)p$ by comparing the returned value with $(1-\epsilon)p$. The exact decision question, without that gap, remains open here.

## Two monotone products

Assume $1\le k\le m$. Let $X_i$ be the approval score of candidate $i$. Put $S_i(t)=\Pr(X_i\ge t)$ and $F_i(t)=\Pr(X_i\le t)$. These are rational sequences computable by multiplying the generating linear factors. They are log-concave on their positive supports, which are intervals. For completeness, for a nonnegative sequence $a$ with interval support and decreasing successive ratios, the matrix $(a_{j-i})_{i,j}$ has nonnegative minors of order two. This follows by comparing the product at two inner indices with the product at the two outer indices of equal sum. Multiplying such matrices preserves this property by the two-row Cauchy--Binet formula and implements convolution. This proves the claim for sums of independent Bernoulli variables and then for either tail by convolving with a string of $n+1$ ones pointing in the appropriate direction and restricting to $[0,n]$. Deterministic entries are allowed.

For any fixed committee define
$$
 G_t=\prod_{i\in W} S_i(t),\qquad H_t=\prod_{i\notin W} F_i(t),\qquad g_t=G_t H_t.
$$
All three products are log-concave. $G$ decreases weakly and $H$ increases weakly. A committee wins exactly when every member scores at least as high as every outsider, by exchanging an inverted pair. Hence, with $G_{n+1}=0$, independence gives the formula of [1, Theorem 5],
$$
 P(W)=\sum_{t=0}^n (G_t-G_{t+1})H_t .
$$
For $0\le l\le r\le n$ use its restriction
$$
 B_{lr}(G,H)=\sum_{t=l}^{r-1}(G_t-G_{t+1})H_t+G_rH_r
 =G_lH_l+\sum_{t=l+1}^r G_t(H_t-H_{t-1}).
$$
This expression is nondecreasing in either sequence with the other fixed and monotone as above. It is at most $P(W)$, by the first expression for the left tail and the second for the right tail. It scales by $ab$ on replacing $G,H$ by $aG,bH$ for positive constants $a,b$.

## Cropping the range of thresholds

Take an optimal committee, used to prove existence of a good enumeration choice. The optimum is positive since some realization of positive probability has a winner. Choose a mode $p$ of $g$, with $g_p>0$. For $t<p$ put $a_t=1-G_{t+1}/G_t$, and for $t>p$ put $b_t=1-H_{t-1}/H_t$. The denominators here are positive. We have the exact identity
$$
 P(W)=g_p+\sum_{t<p}g_t a_t+\sum_{t>p}g_t b_t .
$$
Indeed split the sum at $p$ and use the two expressions for $B$. The coefficients on either side are nonincreasing as one moves away from $p$, by log-concavity of $G,H$.

Let $0<\eta<1/2$ and retain the integer interval $[l,r]$ on which $g_t\ge\eta g_p$. Then
$$
 B_{lr}(G,H)\ge (1-2\eta)P(W). \tag{1}
$$
For example, if $d=r+1-p$ and the right tail is nonempty, log-concavity gives $g_{p+d+i}\le\eta g_{p+i}$ for $i\ge 0$ as long as the indices are present. This follows by comparing products of $d$ adjacent ratios, and extends past the support by zero. Also $b_{p+d+i}\le b_{p+i}$ for $i>0$ and $b_{p+d}\le 1$. Thus the lost right sum is at most $\eta$ times the center and right sum together. The left side has the same estimate. Counting the center twice proves (1).

## Few knots, with few choices of their locations

Use logarithms to base two. Set $L=\lceil\log_2(1/\eta)\rceil$ and $K=\lceil (L+1)/\eta\rceil$. The algorithm enumerates $l,p,r$ with $l\le p\le r$. On the desired interval $\log_2 g$ has range at most $L$. From each outer endpoint toward $p$ lay a mesh as follows. At distance $d$ from that endpoint take an integer step
$$
 \max(1,\lfloor d/K\rfloor),
$$
shortening the last step to land on $p$. There are $O(K\log(2n))$ mesh vertices, since for $d\ge 2K$ each unshortened step multiplies $d$ by at least $1+1/(2K)$. Each step longer than one has variation of $\log_2 g$ at most $\eta$. Indeed along the inward direction the function is increasing and concave, so its next average slope is at most $L/d$ when $d>0$.

On either side start at the outer endpoint, repeatedly keeping the farthest subsequent mesh vertex whose value differs from the current one by at most $\eta$. If none is available, keep the next vertex. Stop at $p$. Each gap either spans just one integer step or has variation at most $\eta$. Every two consecutive gaps together change the value by more than $\eta$, by the farthest choice or the forced step. Thus at most $4K+5$ knots suffice overall. This thinning uses the unknown optimum only for an existence argument. The algorithm tries all subsets of the mesh of that bounded size containing the endpoints and $p$.

For positive sequences define $\widetilde G,\widetilde H$ by linear interpolation of their logarithms between these knots, then exponentiation. They remain monotone in the required directions. They are pointwise lower bounds by log-concavity. On the optimal choice of knots the two nonnegative logarithmic interpolation errors sum to the interpolation error of $\log_2 g$. This is at most $\eta$ inside each gap, by monotonicity and the variation bound. At knots the error is zero. Thus both interpolants are at least $2^{-\eta}$ times the corresponding original sequence.

## A balanced dynamic program

Fix one enumerated set of knots. For each candidate there are two possible decisions, contributing $S_i$ to $G$ or $F_i$ to $H$ and contributing the constant one to the other product. Disallow any decision with a zero at one of the two endpoints in its chosen factor. The desired optimum survives on its guessed interval. Let $Q=\lceil m/\eta\rceil$.

For each decision store the number chosen (zero or one) and the following integers, for both contributed sequences $A$.

* At $t=l,r$ store $\lfloor-Q\log_2 A_t\rfloor$.
* At each strictly interior knot $t$ store $\lfloor Q D_t(A)\rfloor$, where
$$
 D_t(A)=\log_2 A_t-
 \frac{r-t}{r-l}\log_2 A_l-
 \frac{t-l}{r-l}\log_2 A_r.
$$

When $l=r$ no interior data are needed. The $D_t$ are nonnegative by log-concavity. All unrounded statistics are additive on multiplying sequences. Furthermore, for the optimal committee on the correct guesses,
$$
 0\le D_t(G),D_t(H)\le D_t(g)\le L. \tag{2}
$$
This bound is the reason to separate the endpoints.

Merge candidate lists in a balanced binary tree of height at most $h=\max(1,\lceil\log_2 m\rceil)$. At each node try all pairs of child records, adding their integer statistics and retaining a witness. Discard counts exceeding $k$. Group records by their exact count and four exact integer endpoint sums. Within a group retain one arbitrary representative per tuple of interior buckets. Zero is its own bucket. Positive integer sums use half-open intervals
$$
 [\rho^j,\rho^{j+1}),\qquad
 \rho=1+1/J,\qquad J=\lceil 4h(L+1)/\eta\rceil,\qquad j=0,1,\dots .
$$
Keep the actual integer sums of each representative.

For any feasible committee of the subtree, there is a record with the same count and endpoint sums and with every interior sum within a factor $\rho^u$ in both directions at height $u$, with zeros exact. Here feasibility includes the count cap. This follows by induction since addition preserves two-sided relative bounds on nonnegative data and each merge loses at most a factor $\rho$. Leaves can keep both decisions.

At the root $\rho^h\le\exp(\eta/(4(L+1)))\le 1+\eta/(L+1)$. For the witness tracking the optimum, each endpoint logarithm differs by at most $m/Q\le\eta$, due to the floors. By (2) each optimal interior sum divided by $Q$ is at most $L$. Thus the difference from bucketing, divided by $Q$, is at most $\eta$, with another $\eta$ for the difference of the two floor errors. Combining the endpoint chord and interior statistics, all knot logarithms change by at most $3\eta$.

Interpolate the witness products in log space. These interpolants dominate $2^{-3\eta}$ times the optimal interpolants, and the actual witness products dominate their own interpolants. Consequently, throughout the core each witness product dominates $2^{-4\eta}$ times its optimal counterpart. Monotonicity, scaling and (1) show that the witness probability is at least
$$
 (1-2\eta)2^{-8\eta}\mathrm{OPT}\ge (1-10\eta)\mathrm{OPT}.
$$
Take $\eta=\epsilon/16$ and evaluate all retained size-$k$ witnesses at the root exactly, returning the best over all guesses.

## Bit complexity

The generating polynomials can use the product of input denominators in each column as a common denominator. Every positive tail probability is at least $2^{-O(N)}$, and the same bound holds for a product involving at most one tail from each candidate. In particular all integer sums used above are bounded by $O(QN)$, including the chord deficits. No real number oracle is needed. An endpoint statistic is the floor of the base-two logarithm of a rational power with integer exponent $Q$. For an interior statistic put
$$
 R=\frac{A_t^{r-l}}{A_l^{r-t} A_r^{t-l}} .
$$
The required integer is $\lfloor\lfloor\log_2(R^Q)\rfloor/(r-l)\rfloor$, computable by bit lengths and an integer comparison. The rational bucket boundaries also admit exact comparisons by integer arithmetic. The exponents and all bit lengths here are bounded by a fixed polynomial in $N$ and $1/\eta$.

There are at most $O(K)$ interior coordinates. Each has $O(1+J\log(2QN))$ buckets. The count and four endpoint sums require only a fixed polynomial number of possibilities. The mesh subsets contribute at most $(O(K\log(2n)))^{O(K)}$ choices. Trying all pairs of records at a merge only squares the table-size bound. Combining these bounds and exact evaluation gives a running time bounded by
$$
 N^{O(1)}\big((2/\eta)\log(2N)\big)^{O(K)}.
$$
For any $d\ge 1$ the maximum of $x^d e^{-x}$ is $(d/e)^d$. Hence $\log^d(2N)\le 2N(d/e)^d$ for natural logarithms. With $K=O(\epsilon^{-1}\log(2/\epsilon))$ this gives the stated running time.

## References and limitations

1. H. Aziz, Y. Guo, V. R. Kagita, B. Rastegari and M. Suzuki, [arXiv:2503.00885](https://arxiv.org/abs/2503.00885), particularly Theorem 5 and Section 7.
2. [Left to Solve, the three-valued approval question](https://lefttosolve.com/p/swm-committee-probability-three-valued-approval-complexity).

The scheme uses independence of the candidate scores. Its accuracy dependence is substantial. An exponentially small gap in the decision question cannot be resolved in polynomial time by the running-time estimate above. This paper proof has not been formalized in Lean.
